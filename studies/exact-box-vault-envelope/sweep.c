/* Closed catalogue and adversarial controls only. See README.md for bounds. */
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef uint64_t U;
typedef struct { U n, d; } Ratio;
typedef struct { U lo, hi; } Range;
typedef struct {
    /* mm, twentieths of mm, hundredths of mm, 1e-5, mm, 1e-2, MPa */
    Range span, rise, depth, eta, spread, mu, fc;
} Box;

static void require(bool ok, const char *why)
{
    if (!ok) {
        fprintf(stderr, "%s\n", why);
        exit(EXIT_FAILURE);
    }
}

/* Compare nonnegative rationals by continued fractions, without cross products. */
static int cmp(Ratio a, Ratio b)
{
    int order = 1;
    for (;;) {
        U x = a.n / a.d, y = b.n / b.d;
        if (x != y)
            return x > y ? order : -order;
        U r = a.n % a.d, s = b.n % b.d;
        if (!r || !s)
            return r == s ? 0 : (r ? order : -order);
        a = (Ratio){a.d, r};
        b = (Ratio){b.d, s};
        order = -order;
    }
}

static U seat(U delta)
{
    return delta * (20 - delta);
}

/* A and B in units of 1/2000000 mm. Return six times peak eccentricity in mm. */
static Ratio kern_depth(U f, U b, U eta)
{
    U a = (f - b) * eta;
    b *= 100000;
    if (a <= 2*b)
        return (Ratio){6*b, 2000000};
    return (Ratio){6*a*a, 8000000*(a - b)};
}

static const U nominal_lo = 390565475, nominal_hi = 390565476;
static const U robust_lo = 390555929, robust_hi = 390555930;

static bool instability(Ratio load, U eta)
{
    /* Outward brackets verified by modes.py. Abort on an unresolved comparison. */
    Ratio lo = {robust_lo, 1000000000}, hi = {25, 64};
    if (eta == 12500) {
        hi = (Ratio){robust_hi, 1000000000};
    } else if (eta == 10000) {
        lo.n = nominal_lo;
        hi = (Ratio){nominal_hi, 1000000000};
    }
    if (cmp(load, lo) <= 0)
        return false;
    require(cmp(load, hi) >= 0, "refine the fold bracket");
    return true;
}

static unsigned mask(const Box *box, U pitch, Ratio *thrust)
{
    U left = seat(box->spread.lo), right = seat(box->spread.hi);
    U bmin = left < right ? left : right;
    U b = box->spread.hi < 10 ? right : (box->spread.lo > 10 ? left : 100);
    U g = box->rise.lo - b, t = box->depth.lo, eta = box->eta.hi;
    U l = box->span.hi;
    require(pitch % 25 == 0 && l % 10 == 0, "inexact catalogue scaling");
    Ratio h = {(pitch/25)*l*l, 2*g};
    *thrust = h;
    unsigned failed = 0;
    if (cmp(kern_depth(box->rise.hi, b, eta), (Ratio){t, 100}) > 0)
        failed |= 1;
    if ((200000 + eta)*(box->rise.hi - bmin) > 10000*box->mu.lo*box->span.lo)
        failed |= 2;
    /* At minimum rise compare 6 E to t_mm (fc * 300 * t_mm / H - 1). */
    U capacity = box->fc.lo * 3*t*h.d;
    if (capacity < h.n ||
        cmp(kern_depth(box->rise.lo, b, eta), (Ratio){t*(capacity-h.n), 100*h.n}) > 0)
        failed |= 4;
    U k = l/10;
    if (instability((Ratio){pitch*k*k*k*k, t*g*g*g}, eta))
        failed |= 8;
    return failed;
}

static Range endpoint(Range r, unsigned bit)
{
    U x = bit & 1 ? r.hi : r.lo;
    return (Range){x, x};
}

static int branches(U p)
{
    /* Our probes lie in (1/4,1/2), with three axial roots, plus two if |x| < 3/4
       on the off-axis circle. P is in units of 2^-57. */
    U d = UINT64_C(1) << 57;
    require(d/4 < p && p < d/2, "outside axial three-root interval");
    return 3 + 2*(64*(p - d/4) < 9*d);
}

static void controls(void)
{
    require(cmp(kern_depth(8100, 100, 2500), (Ratio){30, 1}) == 0 &&
            cmp(kern_depth(8100, 100, 0), (Ratio){30, 1}) == 0, "support maximum");
    require(cmp((Ratio){UINT64_MAX, UINT64_MAX-1},
                (Ratio){UINT64_MAX-1, UINT64_MAX-2}) < 0, "fraction comparison");
    printf("folds %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
           nominal_lo, nominal_hi, robust_lo, robust_hi);
    Box trap = {{9030, 9050}, {6349, 6351}, {6122, 6124}, {11199, 11201},
                {2, 14}, {24, 26}, {29, 31}};
    Ratio h;
    unsigned passes = 0;
    for (unsigned i = 0; i < 128; ++i) {
        Box p = {endpoint(trap.span, i), endpoint(trap.rise, i >> 1),
                 endpoint(trap.depth, i >> 2), endpoint(trap.eta, i >> 3),
                 endpoint(trap.spread, i >> 4), endpoint(trap.mu, i >> 5),
                 endpoint(trap.fc, i >> 6)};
        passes += mask(&p, 875, &h) == 0;
    }
    Box point = {{9040, 9040}, {6350, 6350}, {6123, 6123}, {11200, 11200},
                 {10, 10}, {25, 25}, {30, 30}};
    require(passes == 128 && mask(&trap, 875, &h) == 9 && mask(&point, 875, &h) == 9 &&
            mask(&trap, 600, &h) == 1 && mask(&point, 600, &h) == 1,
            "corner-pass control");
    Ratio depth = kern_depth(6350, seat(10), 11200);
    U d = UINT64_C(1) << 49, t = 245*(d/4), p = UINT64_C(25) << 51;
    printf("controls %u %d %d %d %d %d\n", passes,
           cmp(depth, (Ratio){t-1, d}) > 0, cmp(depth, (Ratio){t, d}) > 0,
           cmp(depth, (Ratio){t+1, d}) > 0, branches(p-1), branches(p+1));
}

typedef struct {
    U t, f, s;
    Ratio material, thrust;
} Design;

enum { COUNT = 26 * 43 * 21 };
static Design front[COUNT];
static size_t size;

static bool dominates(Design a, Design b)
{
    int m = cmp(a.material, b.material), h = cmp(a.thrust, b.thrust);
    return m <= 0 && h <= 0 && (m < 0 || h < 0);
}

/* Maintain the undominated set online, independently of Python's sorted scan. */
static void insert(Design d)
{
    for (size_t i = 0; i < size; ) {
        if (dominates(front[i], d))
            return;
        if (dominates(d, front[i]))
            front[i] = front[--size];
        else
            ++i;
    }
    require(size < COUNT, "front overflow");
    front[size++] = d;
}

static int compare_design(const void *a, const void *b)
{
    const Design *x = a, *y = b;
    int m = cmp(x->material, y->material);
    if (m) return m;
    if (x->t != y->t) return x->t > y->t ? 1 : -1;
    if (x->f != y->f) return x->f > y->f ? 1 : -1;
    return (x->s > y->s) - (x->s < y->s);
}

static void print_ratio(Ratio r)
{
    U a = r.n, b = r.d;
    while (b) {
        U rem = a % b;
        a = b;
        b = rem;
    }
    printf(" %" PRIu64, r.n/a);
    if (r.d != a)
        printf("/%" PRIu64, r.d/a);
}

static Box catalogue(U t, U f, U tolerance)
{
    U r = 100*tolerance, d = 200*tolerance;
    return (Box){{9000 - 20*tolerance, 9000 + 20*tolerance},
                 {20*f - r, 20*f + r}, {100*t - d, 100*t + d},
                 {10000 - 2500*tolerance, 10000 + 2500*tolerance},
                 {8 - 6*tolerance, 8 + 6*tolerance},
                 {20 - 3*tolerance, 20 + 3*tolerance},
                 {18 - 3*tolerance, 18 + 3*tolerance}};
}

static void replay(void)
{
    unsigned total = 0, nominal = 0, robust = 0;
    controls();
    for (U t = 50; t <= 100; t += 2) {
        for (U f = 210; f <= 420; f += 5) {
            Box point = catalogue(t, f, 0), box = catalogue(t, f, 1);
            for (U s = 400; s <= 900; s += 25) {
                Ratio h;
                unsigned n = mask(&point, s, &h);
                unsigned b = mask(&box, s, &h);
                printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %u %u\n", t, f, s, n, b);
                ++total;
                nominal += n == 0;
                robust += b == 0;
                if (!b)
                    insert((Design){t, f, s, {24*s + 300*(t - 24), s}, h});
            }
        }
    }
    require(total == COUNT, "incomplete catalogue");
    qsort(front, size, sizeof *front, compare_design);
    printf("total %u %u %u %zu\n", total, nominal, robust, size);
    for (size_t i = 0; i < size; ++i) {
        Design d = front[i];
        printf("front %" PRIu64 " %" PRIu64 " %" PRIu64, d.t, d.f, d.s);
        print_ratio(d.material);
        print_ratio(d.thrust);
        putchar('\n');
    }
}

static void benchmark(void)
{
    /* Volatile dispatch ensures the compiler actually runs each repeated box. */
    unsigned (*volatile classify)(const Box *, U, Ratio *) = mask;
    const U repeats = 128;
    U passed = 0;
    struct timespec a, b;
    require(timespec_get(&a, TIME_UTC) == TIME_UTC, "clock");
    for (U i = 0; i < repeats; ++i) {
        for (U t = 50; t <= 100; t += 2) {
            for (U f = 210; f <= 420; f += 5) {
                Box box = catalogue(t, f, 1);
                for (U s = 400; s <= 900; s += 25) {
                    Ratio h;
                    passed += classify(&box, s, &h) == 0;
                }
            }
        }
    }
    require(timespec_get(&b, TIME_UTC) == TIME_UTC, "clock");
    require(passed == repeats*5022, "benchmark pass count");
    int64_t ns = (int64_t)(b.tv_sec - a.tv_sec)*1000000000 + b.tv_nsec - a.tv_nsec;
    require(ns > 0, "clock interval");
    U rate = repeats*COUNT*1000000000/(U)ns;
    printf("%" PRIu64 " boxes/s (%" PRIu64 " boxes, %" PRId64 " ns)\n",
           rate, repeats*COUNT, ns);
    require(rate >= 1000000, "throughput below 1M boxes/s");
}

int main(int argc, char **argv)
{
    if (argc == 1)
        replay();
    else if (argc == 2 && strcmp(argv[1], "--bench") == 0)
        benchmark();
    else
        return EXIT_FAILURE;
    return fflush(stdout) == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
