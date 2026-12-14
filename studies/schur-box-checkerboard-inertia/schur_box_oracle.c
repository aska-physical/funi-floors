/*
 * Independent ISO C11 zero-float exact-Q Schur-box and Bernstein inertia oracle
 * for coupled funicular checkerboard floor slabs (aska-physical/funi-floors).
 *
 * - Zero floating-point operations anywhere in this compilation unit.
 * - Zero external dependencies beyond the C11 standard library.
 * - Arbitrary-precision BigInt (base 10^9, Knuth Algorithm D) and exact BigRat.
 * - Pure-integer multivariate Bernstein tensor evaluation (zero inner GCDs).
 * - Bordering characteristic-polynomial leading principal minors, exact synthetic
 *   wall division, deterministic round-robin DFS bisection, and exact Sylvester
 *   congruence inertia verification.
 * - Emits byte-identical canonical JSON to replay.py (0 bytes stderr).
 */

#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define BI_BASE 1000000000ULL
#define MAX_VARS 4
#define MAX_DIM 6

static void die(const char *msg) {
    fprintf(stderr, "FATAL: %s\n", msg);
    exit(1);
}

static void *xmalloc(size_t n) {
    void *p = malloc(n ? n : 1);
    if (!p) {
        die("out of memory");
    }
    return p;
}

static void *xcalloc(size_t nmemb, size_t size) {
    void *p = calloc(nmemb ? nmemb : 1, size ? size : 1);
    if (!p) {
        die("out of memory");
    }
    return p;
}

static void *xrealloc(void *ptr, size_t n) {
    void *p = realloc(ptr, n ? n : 1);
    if (!p) {
        die("out of memory");
    }
    return p;
}

/* ============================================================================
 * Arbitrary-precision signed integer BigInt (base 10^9, little-endian limbs)
 * ============================================================================ */

typedef struct {
    int sign;       /* -1, 0, +1 */
    size_t len;
    size_t cap;
    uint32_t *d;
} BigInt;

static void bi_init(BigInt *a) {
    a->sign = 0;
    a->len = 0;
    a->cap = 0;
    a->d = NULL;
}

static void bi_free(BigInt *a) {
    free(a->d);
    a->d = NULL;
    a->len = 0;
    a->cap = 0;
    a->sign = 0;
}

static void bi_reserve(BigInt *a, size_t need) {
    if (need > a->cap) {
        size_t ncap = a->cap ? a->cap : 4;
        while (ncap < need) {
            if (ncap > SIZE_MAX / 2 / sizeof(uint32_t)) {
                die("BigInt capacity overflow");
            }
            ncap *= 2;
        }
        a->d = (uint32_t *)xrealloc(a->d, ncap * sizeof(uint32_t));
        a->cap = ncap;
    }
}

static void bi_trim(BigInt *a) {
    while (a->len > 0 && a->d[a->len - 1] == 0) {
        a->len--;
    }
    if (a->len == 0) {
        a->sign = 0;
    }
}

static void bi_set_zero(BigInt *a) {
    a->sign = 0;
    a->len = 0;
}

static void bi_set_u64(BigInt *a, uint64_t v) {
    if (v == 0) {
        bi_set_zero(a);
        return;
    }
    bi_reserve(a, 3);
    a->len = 0;
    while (v > 0) {
        a->d[a->len++] = (uint32_t)(v % BI_BASE);
        v /= BI_BASE;
    }
    a->sign = 1;
}

static void bi_set_i64(BigInt *a, int64_t v) {
    if (v == 0) {
        bi_set_zero(a);
        return;
    }
    uint64_t mag = (v < 0) ? (uint64_t)(-(v + 1)) + 1ULL : (uint64_t)v;
    bi_set_u64(a, mag);
    a->sign = (v < 0) ? -1 : 1;
}

static void bi_copy(BigInt *dst, const BigInt *src) {
    if (dst == src) {
        return;
    }
    if (src->len == 0) {
        bi_set_zero(dst);
        return;
    }
    bi_reserve(dst, src->len);
    memcpy(dst->d, src->d, src->len * sizeof(uint32_t));
    dst->len = src->len;
    dst->sign = src->sign;
}

static void bi_neg_inplace(BigInt *a) {
    if (a->sign != 0) {
        a->sign = -a->sign;
    }
}

static bool bi_is_zero(const BigInt *a) {
    return a->sign == 0;
}

static bool bi_is_one(const BigInt *a) {
    return a->sign == 1 && a->len == 1 && a->d[0] == 1;
}

static int bi_cmp_abs(const BigInt *a, const BigInt *b) {
    if (a->len != b->len) {
        return (a->len < b->len) ? -1 : 1;
    }
    for (size_t i = a->len; i > 0; i--) {
        if (a->d[i - 1] != b->d[i - 1]) {
            return (a->d[i - 1] < b->d[i - 1]) ? -1 : 1;
        }
    }
    return 0;
}

static int bi_cmp(const BigInt *a, const BigInt *b) {
    if (a->sign != b->sign) {
        return (a->sign < b->sign) ? -1 : 1;
    }
    if (a->sign == 0) {
        return 0;
    }
    return a->sign * bi_cmp_abs(a, b);
}

static void bi_add_abs(BigInt *out, const BigInt *a, const BigInt *b) {
    size_t n = (a->len > b->len) ? a->len : b->len;
    bi_reserve(out, n + 1);
    uint64_t carry = 0;
    for (size_t i = 0; i < n; i++) {
        uint64_t sum = carry;
        if (i < a->len) {
            sum += a->d[i];
        }
        if (i < b->len) {
            sum += b->d[i];
        }
        if (sum >= BI_BASE) {
            out->d[i] = (uint32_t)(sum - BI_BASE);
            carry = 1;
        } else {
            out->d[i] = (uint32_t)sum;
            carry = 0;
        }
    }
    if (carry) {
        out->d[n++] = 1;
    }
    out->len = n;
    out->sign = n ? 1 : 0;
}

/* Requires |a| >= |b| */
static void bi_sub_abs(BigInt *out, const BigInt *a, const BigInt *b) {
    bi_reserve(out, a->len);
    int64_t borrow = 0;
    for (size_t i = 0; i < a->len; i++) {
        int64_t diff = (int64_t)a->d[i] - borrow - (i < b->len ? (int64_t)b->d[i] : 0);
        if (diff < 0) {
            diff += (int64_t)BI_BASE;
            borrow = 1;
        } else {
            borrow = 0;
        }
        out->d[i] = (uint32_t)diff;
    }
    out->len = a->len;
    out->sign = 1;
    bi_trim(out);
}

static void bi_add(BigInt *out, const BigInt *a, const BigInt *b) {
    BigInt tmp;
    bi_init(&tmp);
    if (a->sign == 0) {
        bi_copy(&tmp, b);
    } else if (b->sign == 0) {
        bi_copy(&tmp, a);
    } else if (a->sign == b->sign) {
        bi_add_abs(&tmp, a, b);
        tmp.sign = a->sign;
    } else {
        int c = bi_cmp_abs(a, b);
        if (c == 0) {
            bi_set_zero(&tmp);
        } else if (c > 0) {
            bi_sub_abs(&tmp, a, b);
            tmp.sign = a->sign;
        } else {
            bi_sub_abs(&tmp, b, a);
            tmp.sign = b->sign;
        }
    }
    bi_copy(out, &tmp);
    bi_free(&tmp);
}

static void bi_sub(BigInt *out, const BigInt *a, const BigInt *b) {
    BigInt nb = *b;
    nb.sign = -nb.sign;
    bi_add(out, a, &nb);
}

static void bi_mul_u32(BigInt *out, const BigInt *a, uint32_t m) {
    if (a->sign == 0 || m == 0) {
        bi_set_zero(out);
        return;
    }
    BigInt tmp;
    bi_init(&tmp);
    bi_reserve(&tmp, a->len + 1);
    uint64_t carry = 0;
    for (size_t i = 0; i < a->len; i++) {
        uint64_t prod = (uint64_t)a->d[i] * (uint64_t)m + carry;
        tmp.d[i] = (uint32_t)(prod % BI_BASE);
        carry = prod / BI_BASE;
    }
    tmp.len = a->len;
    if (carry) {
        tmp.d[tmp.len++] = (uint32_t)carry;
    }
    tmp.sign = a->sign;
    bi_copy(out, &tmp);
    bi_free(&tmp);
}

static void bi_mul(BigInt *out, const BigInt *a, const BigInt *b) {
    if (a->sign == 0 || b->sign == 0) {
        bi_set_zero(out);
        return;
    }
    size_t n = a->len + b->len;
    uint32_t *buf = (uint32_t *)xcalloc(n, sizeof(uint32_t));
    for (size_t i = 0; i < a->len; i++) {
        uint64_t carry = 0;
        uint64_t ai = a->d[i];
        for (size_t j = 0; j < b->len; j++) {
            uint64_t cur = buf[i + j] + ai * (uint64_t)b->d[j] + carry;
            buf[i + j] = (uint32_t)(cur % BI_BASE);
            carry = cur / BI_BASE;
        }
        size_t k = i + b->len;
        while (carry > 0) {
            uint64_t cur = buf[k] + carry;
            buf[k] = (uint32_t)(cur % BI_BASE);
            carry = cur / BI_BASE;
            k++;
        }
    }
    bi_reserve(out, n);
    memcpy(out->d, buf, n * sizeof(uint32_t));
    free(buf);
    out->len = n;
    out->sign = a->sign * b->sign;
    bi_trim(out);
}

static uint32_t bi_divmod_u32(BigInt *q_out, const BigInt *a, uint32_t v) {
    if (v == 0) {
        die("division by zero u32");
    }
    if (a->sign == 0) {
        if (q_out) {
            bi_set_zero(q_out);
        }
        return 0;
    }
    BigInt q;
    bi_init(&q);
    bi_reserve(&q, a->len);
    q.len = a->len;
    uint64_t rem = 0;
    for (size_t i = a->len; i > 0; i--) {
        uint64_t cur = rem * BI_BASE + a->d[i - 1];
        q.d[i - 1] = (uint32_t)(cur / v);
        rem = cur % v;
    }
    q.sign = a->sign;
    bi_trim(&q);
    if (q_out) {
        bi_copy(q_out, &q);
    }
    bi_free(&q);
    return (uint32_t)rem;
}

/* Unsigned Knuth Algorithm D: |a| = q * |b| + r, 0 <= r < |b|. */
static void bi_divmod_abs(BigInt *q_out, BigInt *r_out, const BigInt *a, const BigInt *b) {
    if (b->sign == 0) {
        die("BigInt division by zero");
    }
    int c = bi_cmp_abs(a, b);
    if (c < 0) {
        if (q_out) {
            bi_set_zero(q_out);
        }
        if (r_out) {
            bi_copy(r_out, a);
            if (r_out->sign < 0) {
                r_out->sign = 1;
            }
        }
        return;
    }
    if (c == 0) {
        if (q_out) {
            bi_set_u64(q_out, 1);
        }
        if (r_out) {
            bi_set_zero(r_out);
        }
        return;
    }
    if (b->len == 1) {
        BigInt q;
        bi_init(&q);
        uint32_t rem = bi_divmod_u32(&q, a, b->d[0]);
        if (q.sign < 0) {
            q.sign = 1;
        }
        if (q_out) {
            bi_copy(q_out, &q);
        }
        if (r_out) {
            bi_set_u64(r_out, rem);
        }
        bi_free(&q);
        return;
    }

    size_t n = b->len;
    size_t m = a->len - n;
    uint32_t norm = (uint32_t)(BI_BASE / ((uint64_t)b->d[n - 1] + 1ULL));

    BigInt u, v;
    bi_init(&u);
    bi_init(&v);
    bi_mul_u32(&u, a, norm);
    bi_mul_u32(&v, b, norm);
    u.sign = 1;
    v.sign = 1;
    bi_reserve(&u, a->len + 1);
    while (u.len <= a->len) {
        u.d[u.len++] = 0;
    }

    BigInt q;
    bi_init(&q);
    bi_reserve(&q, m + 1);
    memset(q.d, 0, (m + 1) * sizeof(uint32_t));
    q.len = m + 1;
    q.sign = 1;

    uint64_t v_hi = v.d[n - 1];
    uint64_t v_hi2 = v.d[n - 2];

    for (size_t jj = m + 1; jj > 0; jj--) {
        size_t j = jj - 1;
        uint64_t num = (uint64_t)u.d[j + n] * BI_BASE + (uint64_t)u.d[j + n - 1];
        uint64_t qhat = num / v_hi;
        uint64_t rhat = num % v_hi;
        if (qhat >= BI_BASE) {
            qhat = BI_BASE - 1;
            rhat = num - qhat * v_hi;
        }
        while (rhat < BI_BASE && qhat * v_hi2 > rhat * BI_BASE + (uint64_t)u.d[j + n - 2]) {
            qhat--;
            rhat += v_hi;
        }
        /* Subtract qhat * v from u[j .. j+n] */
        uint64_t k_carry = 0;
        for (size_t i = 0; i < n; i++) {
            uint64_t prod = qhat * (uint64_t)v.d[i] + k_carry;
            uint32_t plo = (uint32_t)(prod % BI_BASE);
            k_carry = prod / BI_BASE;
            if (u.d[j + i] >= plo) {
                u.d[j + i] -= plo;
            } else {
                u.d[j + i] = (uint32_t)((uint64_t)u.d[j + i] + BI_BASE - (uint64_t)plo);
                k_carry++;
            }
        }
        int64_t top_diff = (int64_t)u.d[j + n] - (int64_t)k_carry;
        if (top_diff < 0) {
            /* Add back v once (Knuth D6) */
            qhat--;
            uint64_t carry = 0;
            for (size_t i = 0; i < n; i++) {
                uint64_t sum = (uint64_t)u.d[j + i] + (uint64_t)v.d[i] + carry;
                if (sum >= BI_BASE) {
                    u.d[j + i] = (uint32_t)(sum - BI_BASE);
                    carry = 1;
                } else {
                    u.d[j + i] = (uint32_t)sum;
                    carry = 0;
                }
            }
            int64_t fixed_top = top_diff + (int64_t)carry;
            if (fixed_top < 0 || fixed_top >= (int64_t)BI_BASE) {
                die("Knuth D6 add-back range error");
            }
            u.d[j + n] = (uint32_t)fixed_top;
        } else {
            u.d[j + n] = (uint32_t)top_diff;
        }
        q.d[j] = (uint32_t)qhat;
    }

    bi_trim(&q);
    if (q_out) {
        bi_copy(q_out, &q);
    }
    if (r_out) {
        u.len = n;
        u.sign = 1;
        bi_trim(&u);
        bi_divmod_u32(r_out, &u, norm);
        if (r_out->sign < 0) {
            r_out->sign = 1;
        }
    }
    bi_free(&u);
    bi_free(&v);
    bi_free(&q);
}

static void bi_divexact(BigInt *q_out, const BigInt *a, const BigInt *b) {
    BigInt r;
    bi_init(&r);
    bi_divmod_abs(q_out, &r, a, b);
    if (!bi_is_zero(&r)) {
        die("bi_divexact had nonzero remainder");
    }
    if (!bi_is_zero(q_out)) {
        q_out->sign = a->sign * b->sign;
    }
    bi_free(&r);
}

static void bi_gcd(BigInt *out, const BigInt *a_in, const BigInt *b_in) {
    BigInt a, b, r;
    bi_init(&a);
    bi_init(&b);
    bi_init(&r);
    bi_copy(&a, a_in);
    bi_copy(&b, b_in);
    if (a.sign < 0) {
        a.sign = 1;
    }
    if (b.sign < 0) {
        b.sign = 1;
    }
    while (!bi_is_zero(&b)) {
        bi_divmod_abs(NULL, &r, &a, &b);
        BigInt tmp = a;
        a = b;
        b = r;
        r = tmp;
    }
    bi_copy(out, &a);
    bi_free(&a);
    bi_free(&b);
    bi_free(&r);
}

static void bi_lcm(BigInt *out, const BigInt *a, const BigInt *b) {
    if (bi_is_zero(a) || bi_is_zero(b)) {
        bi_set_zero(out);
        return;
    }
    BigInt g, q;
    bi_init(&g);
    bi_init(&q);
    bi_gcd(&g, a, b);
    bi_divexact(&q, a, &g);
    bi_mul(out, &q, b);
    if (out->sign < 0) {
        out->sign = 1;
    }
    bi_free(&g);
    bi_free(&q);
}

static void bi_print(FILE *fp, const BigInt *a) {
    if (a->sign == 0) {
        fputc('0', fp);
        return;
    }
    if (a->sign < 0) {
        fputc('-', fp);
    }
    fprintf(fp, "%u", a->d[a->len - 1]);
    for (size_t i = a->len - 1; i > 0; i--) {
        fprintf(fp, "%09u", a->d[i - 1]);
    }
}

/* ============================================================================
 * Exact Rational BigRat
 * ============================================================================ */

typedef struct {
    BigInt num;
    BigInt den;
} BigRat;

static void bq_init(BigRat *r) {
    bi_init(&r->num);
    bi_init(&r->den);
    bi_set_u64(&r->den, 1);
}

static void bq_free(BigRat *r) {
    bi_free(&r->num);
    bi_free(&r->den);
}

static void bq_norm(BigRat *r) {
    if (bi_is_zero(&r->den)) {
        die("BigRat zero denominator");
    }
    if (bi_is_zero(&r->num)) {
        bi_set_u64(&r->den, 1);
        return;
    }
    if (r->den.sign < 0) {
        bi_neg_inplace(&r->num);
        bi_neg_inplace(&r->den);
    }
    if (bi_is_one(&r->den)) {
        return;
    }
    BigInt g;
    bi_init(&g);
    bi_gcd(&g, &r->num, &r->den);
    if (!bi_is_one(&g)) {
        BigInt qn, qd;
        bi_init(&qn);
        bi_init(&qd);
        bi_divexact(&qn, &r->num, &g);
        bi_divexact(&qd, &r->den, &g);
        bi_copy(&r->num, &qn);
        bi_copy(&r->den, &qd);
        bi_free(&qn);
        bi_free(&qd);
    }
    bi_free(&g);
}

static void bq_set_i64(BigRat *r, int64_t n, int64_t d) {
    bi_set_i64(&r->num, n);
    bi_set_i64(&r->den, d);
    bq_norm(r);
}

static void bq_set_bi(BigRat *r, const BigInt *n, const BigInt *d) {
    bi_copy(&r->num, n);
    bi_copy(&r->den, d);
    bq_norm(r);
}

static void bq_copy(BigRat *dst, const BigRat *src) {
    bi_copy(&dst->num, &src->num);
    bi_copy(&dst->den, &src->den);
}

static void bq_neg(BigRat *out, const BigRat *a) {
    bq_copy(out, a);
    bi_neg_inplace(&out->num);
}

static bool bq_is_zero(const BigRat *a) {
    return bi_is_zero(&a->num);
}

static int bq_sgn(const BigRat *a) {
    return a->num.sign;
}

static int bq_cmp(const BigRat *a, const BigRat *b) {
    if (a->num.sign != b->num.sign) {
        return (a->num.sign < b->num.sign) ? -1 : 1;
    }
    if (a->num.sign == 0) {
        return 0;
    }
    BigInt lhs, rhs;
    bi_init(&lhs);
    bi_init(&rhs);
    bi_mul(&lhs, &a->num, &b->den);
    bi_mul(&rhs, &b->num, &a->den);
    int c = bi_cmp(&lhs, &rhs);
    bi_free(&lhs);
    bi_free(&rhs);
    return c;
}

static void bq_add(BigRat *out, const BigRat *a, const BigRat *b) {
    if (bq_is_zero(a)) {
        bq_copy(out, b);
        return;
    }
    if (bq_is_zero(b)) {
        bq_copy(out, a);
        return;
    }
    BigInt t1, t2, num, den;
    bi_init(&t1);
    bi_init(&t2);
    bi_init(&num);
    bi_init(&den);
    bi_mul(&t1, &a->num, &b->den);
    bi_mul(&t2, &b->num, &a->den);
    bi_add(&num, &t1, &t2);
    bi_mul(&den, &a->den, &b->den);
    bq_set_bi(out, &num, &den);
    bi_free(&t1);
    bi_free(&t2);
    bi_free(&num);
    bi_free(&den);
}

static void bq_sub(BigRat *out, const BigRat *a, const BigRat *b) {
    BigRat nb;
    bq_init(&nb);
    bq_neg(&nb, b);
    bq_add(out, a, &nb);
    bq_free(&nb);
}

static void bq_mul(BigRat *out, const BigRat *a, const BigRat *b) {
    if (bq_is_zero(a) || bq_is_zero(b)) {
        bq_set_i64(out, 0, 1);
        return;
    }
    BigInt num, den;
    bi_init(&num);
    bi_init(&den);
    bi_mul(&num, &a->num, &b->num);
    bi_mul(&den, &a->den, &b->den);
    bq_set_bi(out, &num, &den);
    bi_free(&num);
    bi_free(&den);
}

static void bq_div(BigRat *out, const BigRat *a, const BigRat *b) {
    if (bq_is_zero(b)) {
        die("BigRat division by zero");
    }
    if (bq_is_zero(a)) {
        bq_set_i64(out, 0, 1);
        return;
    }
    BigInt num, den;
    bi_init(&num);
    bi_init(&den);
    bi_mul(&num, &a->num, &b->den);
    bi_mul(&den, &a->den, &b->num);
    bq_set_bi(out, &num, &den);
    bi_free(&num);
    bi_free(&den);
}

static void bq_mid(BigRat *out, const BigRat *lo, const BigRat *hi) {
    BigRat s, two;
    bq_init(&s);
    bq_init(&two);
    bq_set_i64(&two, 2, 1);
    bq_add(&s, lo, hi);
    bq_div(out, &s, &two);
    bq_free(&s);
    bq_free(&two);
}

static void bq_print_json(FILE *fp, const BigRat *r) {
    fputc('"', fp);
    bi_print(fp, &r->num);
    if (!bi_is_one(&r->den)) {
        fputc('/', fp);
        bi_print(fp, &r->den);
    }
    fputc('"', fp);
}

/* ============================================================================
 * Exact Intervals & Sparse Multivariate Polynomials over Q[x_0..x_{m-1}]
 * ============================================================================ */

typedef struct {
    BigRat lo;
    BigRat hi;
} QInterval;

static void qiv_init(QInterval *iv) {
    bq_init(&iv->lo);
    bq_init(&iv->hi);
}

static void qiv_free(QInterval *iv) {
    bq_free(&iv->lo);
    bq_free(&iv->hi);
}

static void qiv_copy(QInterval *dst, const QInterval *src) {
    bq_copy(&dst->lo, &src->lo);
    bq_copy(&dst->hi, &src->hi);
}

static bool qiv_contains_zero(const QInterval *iv) {
    return bq_sgn(&iv->lo) <= 0 && bq_sgn(&iv->hi) >= 0;
}

typedef struct {
    int exp[MAX_VARS];
    BigRat coef;
} PolyTerm;

typedef struct {
    int n_vars;
    size_t len;
    size_t cap;
    PolyTerm *terms;
} Poly;

static int exp_cmp(const int *a, const int *b, int n_vars) {
    for (int i = 0; i < n_vars; i++) {
        if (a[i] != b[i]) {
            return (a[i] < b[i]) ? -1 : 1;
        }
    }
    return 0;
}

static void poly_init(Poly *p, int n_vars) {
    p->n_vars = n_vars;
    p->len = 0;
    p->cap = 0;
    p->terms = NULL;
}

static void poly_free(Poly *p) {
    for (size_t i = 0; i < p->len; i++) {
        bq_free(&p->terms[i].coef);
    }
    free(p->terms);
    p->terms = NULL;
    p->len = 0;
    p->cap = 0;
}

static void poly_clear(Poly *p) {
    for (size_t i = 0; i < p->len; i++) {
        bq_free(&p->terms[i].coef);
    }
    p->len = 0;
}

static void poly_reserve(Poly *p, size_t need) {
    if (need > p->cap) {
        size_t ncap = p->cap ? p->cap : 8;
        while (ncap < need) {
            if (ncap > SIZE_MAX / 2 / sizeof(PolyTerm)) {
                die("Poly capacity overflow");
            }
            ncap *= 2;
        }
        p->terms = (PolyTerm *)xrealloc(p->terms, ncap * sizeof(PolyTerm));
        p->cap = ncap;
    }
}

static void poly_push_raw(Poly *p, const int *exp, const BigRat *coef) {
    if (bq_is_zero(coef)) {
        return;
    }
    poly_reserve(p, p->len + 1);
    PolyTerm *t = &p->terms[p->len++];
    memset(t->exp, 0, sizeof(t->exp));
    for (int i = 0; i < p->n_vars; i++) {
        t->exp[i] = exp[i];
    }
    bq_init(&t->coef);
    bq_copy(&t->coef, coef);
}

static void poly_copy(Poly *dst, const Poly *src) {
    if (dst == src) {
        return;
    }
    poly_clear(dst);
    dst->n_vars = src->n_vars;
    poly_reserve(dst, src->len);
    for (size_t i = 0; i < src->len; i++) {
        poly_push_raw(dst, src->terms[i].exp, &src->terms[i].coef);
    }
}

static void poly_set_const_q(Poly *p, int n_vars, const BigRat *c) {
    poly_clear(p);
    p->n_vars = n_vars;
    if (!bq_is_zero(c)) {
        int z[MAX_VARS] = {0};
        poly_push_raw(p, z, c);
    }
}

static void poly_set_const_i64(Poly *p, int n_vars, int64_t n, int64_t d) {
    BigRat c;
    bq_init(&c);
    bq_set_i64(&c, n, d);
    poly_set_const_q(p, n_vars, &c);
    bq_free(&c);
}

static void poly_set_var(Poly *p, int n_vars, int idx) {
    poly_clear(p);
    p->n_vars = n_vars;
    int e[MAX_VARS] = {0};
    e[idx] = 1;
    BigRat one;
    bq_init(&one);
    bq_set_i64(&one, 1, 1);
    poly_push_raw(p, e, &one);
    bq_free(&one);
}

static bool poly_eq(const Poly *a, const Poly *b) {
    if (a->n_vars != b->n_vars || a->len != b->len) {
        return false;
    }
    for (size_t i = 0; i < a->len; i++) {
        if (exp_cmp(a->terms[i].exp, b->terms[i].exp, a->n_vars) != 0) {
            return false;
        }
        if (bq_cmp(&a->terms[i].coef, &b->terms[i].coef) != 0) {
            return false;
        }
    }
    return true;
}

static void poly_neg(Poly *out, const Poly *a) {
    poly_copy(out, a);
    for (size_t i = 0; i < out->len; i++) {
        bi_neg_inplace(&out->terms[i].coef.num);
    }
}

static bool poly_eq_neg(const Poly *a, const Poly *b) {
    Poly nb;
    poly_init(&nb, b->n_vars);
    poly_neg(&nb, b);
    bool eq = poly_eq(a, &nb);
    poly_free(&nb);
    return eq;
}

static void poly_add_scaled(Poly *out, const Poly *a, const Poly *b, int b_sign) {
    Poly res;
    poly_init(&res, a->n_vars);
    size_t i = 0, j = 0;
    BigRat tmp;
    bq_init(&tmp);
    while (i < a->len && j < b->len) {
        int c = exp_cmp(a->terms[i].exp, b->terms[j].exp, a->n_vars);
        if (c < 0) {
            poly_push_raw(&res, a->terms[i].exp, &a->terms[i].coef);
            i++;
        } else if (c > 0) {
            if (b_sign < 0) {
                bq_neg(&tmp, &b->terms[j].coef);
                poly_push_raw(&res, b->terms[j].exp, &tmp);
            } else {
                poly_push_raw(&res, b->terms[j].exp, &b->terms[j].coef);
            }
            j++;
        } else {
            if (b_sign < 0) {
                bq_sub(&tmp, &a->terms[i].coef, &b->terms[j].coef);
            } else {
                bq_add(&tmp, &a->terms[i].coef, &b->terms[j].coef);
            }
            if (!bq_is_zero(&tmp)) {
                poly_push_raw(&res, a->terms[i].exp, &tmp);
            }
            i++;
            j++;
        }
    }
    while (i < a->len) {
        poly_push_raw(&res, a->terms[i].exp, &a->terms[i].coef);
        i++;
    }
    while (j < b->len) {
        if (b_sign < 0) {
            bq_neg(&tmp, &b->terms[j].coef);
            poly_push_raw(&res, b->terms[j].exp, &tmp);
        } else {
            poly_push_raw(&res, b->terms[j].exp, &b->terms[j].coef);
        }
        j++;
    }
    bq_free(&tmp);
    poly_copy(out, &res);
    poly_free(&res);
}

static void poly_add(Poly *out, const Poly *a, const Poly *b) {
    poly_add_scaled(out, a, b, 1);
}

static void poly_sub(Poly *out, const Poly *a, const Poly *b) {
    poly_add_scaled(out, a, b, -1);
}

static void poly_scale_q(Poly *out, const Poly *a, const BigRat *s) {
    if (bq_is_zero(s) || a->len == 0) {
        poly_clear(out);
        out->n_vars = a->n_vars;
        return;
    }
    Poly res;
    poly_init(&res, a->n_vars);
    BigRat prod;
    bq_init(&prod);
    for (size_t i = 0; i < a->len; i++) {
        bq_mul(&prod, &a->terms[i].coef, s);
        poly_push_raw(&res, a->terms[i].exp, &prod);
    }
    bq_free(&prod);
    poly_copy(out, &res);
    poly_free(&res);
}

static void poly_scale_i64(Poly *out, const Poly *a, int64_t n, int64_t d) {
    BigRat s;
    bq_init(&s);
    bq_set_i64(&s, n, d);
    poly_scale_q(out, a, &s);
    bq_free(&s);
}

static void poly_insert_add(Poly *p, const int *exp, const BigRat *coef) {
    if (bq_is_zero(coef)) {
        return;
    }
    size_t lo = 0, hi = p->len;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        int c = exp_cmp(p->terms[mid].exp, exp, p->n_vars);
        if (c < 0) {
            lo = mid + 1;
        } else if (c > 0) {
            hi = mid;
        } else {
            BigRat sum;
            bq_init(&sum);
            bq_add(&sum, &p->terms[mid].coef, coef);
            if (bq_is_zero(&sum)) {
                bq_free(&p->terms[mid].coef);
                memmove(&p->terms[mid], &p->terms[mid + 1], (p->len - mid - 1) * sizeof(PolyTerm));
                p->len--;
            } else {
                bq_copy(&p->terms[mid].coef, &sum);
            }
            bq_free(&sum);
            return;
        }
    }
    poly_reserve(p, p->len + 1);
    if (lo < p->len) {
        memmove(&p->terms[lo + 1], &p->terms[lo], (p->len - lo) * sizeof(PolyTerm));
    }
    p->len++;
    memset(p->terms[lo].exp, 0, sizeof(p->terms[lo].exp));
    for (int i = 0; i < p->n_vars; i++) {
        p->terms[lo].exp[i] = exp[i];
    }
    bq_init(&p->terms[lo].coef);
    bq_copy(&p->terms[lo].coef, coef);
}

static void poly_mul(Poly *out, const Poly *a, const Poly *b) {
    if (a->len == 0 || b->len == 0) {
        poly_clear(out);
        out->n_vars = a->n_vars;
        return;
    }
    Poly res;
    poly_init(&res, a->n_vars);
    BigRat prod;
    bq_init(&prod);
    for (size_t i = 0; i < a->len; i++) {
        for (size_t j = 0; j < b->len; j++) {
            int e[MAX_VARS] = {0};
            for (int k = 0; k < a->n_vars; k++) {
                e[k] = a->terms[i].exp[k] + b->terms[j].exp[k];
            }
            bq_mul(&prod, &a->terms[i].coef, &b->terms[j].coef);
            poly_insert_add(&res, e, &prod);
        }
    }
    bq_free(&prod);
    poly_copy(out, &res);
    poly_free(&res);
}

static void poly_eval_point(BigRat *out, const Poly *p, const BigRat *pt) {
    bq_set_i64(out, 0, 1);
    BigRat mon, tmp;
    bq_init(&mon);
    bq_init(&tmp);
    for (size_t i = 0; i < p->len; i++) {
        bq_copy(&mon, &p->terms[i].coef);
        for (int k = 0; k < p->n_vars; k++) {
            int pw = p->terms[i].exp[k];
            for (int r = 0; r < pw; r++) {
                bq_mul(&tmp, &mon, &pt[k]);
                bq_copy(&mon, &tmp);
            }
        }
        bq_add(&tmp, out, &mon);
        bq_copy(out, &tmp);
    }
    bq_free(&mon);
    bq_free(&tmp);
}

/* Exact synthetic division by (x_0 - wall); dies if remainder != 0. */
static void poly_divide_wall_x0(Poly *out, const Poly *p, const BigRat *wall) {
    int m = p->n_vars;
    Poly q;
    poly_init(&q, m);
    bool *used = (bool *)xcalloc(p->len ? p->len : 1, sizeof(bool));
    BigRat carry, tmp;
    bq_init(&carry);
    bq_init(&tmp);

    for (size_t i = 0; i < p->len; i++) {
        if (used[i]) {
            continue;
        }
        int max_deg = p->terms[i].exp[0];
        for (size_t j = i; j < p->len; j++) {
            bool same_rest = true;
            for (int k = 1; k < m; k++) {
                if (p->terms[j].exp[k] != p->terms[i].exp[k]) {
                    same_rest = false;
                    break;
                }
            }
            if (same_rest) {
                used[j] = true;
                if (p->terms[j].exp[0] > max_deg) {
                    max_deg = p->terms[j].exp[0];
                }
            }
        }
        bq_set_i64(&carry, 0, 1);
        for (int deg = max_deg; deg >= 0; deg--) {
            BigRat coeff;
            bq_init(&coeff);
            bq_set_i64(&coeff, 0, 1);
            for (size_t j = i; j < p->len; j++) {
                if (p->terms[j].exp[0] != deg) {
                    continue;
                }
                bool same_rest = true;
                for (int k = 1; k < m; k++) {
                    if (p->terms[j].exp[k] != p->terms[i].exp[k]) {
                        same_rest = false;
                        break;
                    }
                }
                if (same_rest) {
                    bq_copy(&coeff, &p->terms[j].coef);
                    break;
                }
            }
            bq_mul(&tmp, wall, &carry);
            bq_add(&carry, &coeff, &tmp);
            bq_free(&coeff);
            if (deg > 0) {
                if (!bq_is_zero(&carry)) {
                    int eq[MAX_VARS] = {0};
                    eq[0] = deg - 1;
                    for (int k = 1; k < m; k++) {
                        eq[k] = p->terms[i].exp[k];
                    }
                    poly_insert_add(&q, eq, &carry);
                }
            } else {
                if (!bq_is_zero(&carry)) {
                    die("SCHUR_WALL_REMAINDER: nonzero remainder on wall");
                }
            }
        }
    }
    free(used);
    bq_free(&carry);
    bq_free(&tmp);
    poly_copy(out, &q);
    poly_free(&q);
}

/* ============================================================================
 * Pure-Integer Multivariate Bernstein Tensor Evaluation
 * ============================================================================ */

typedef struct {
    int d;
    int degs[MAX_VARS];
    size_t strides[MAX_VARS];
    size_t total;
    BigInt *tensor;
    BigInt base_den;
    int max_deg;
    BigInt *comb; /* (max_deg+1) x (max_deg+1) */
} BernTensor;

static BigInt *comb_at(BernTensor *bt, int n, int k) {
    return &bt->comb[(size_t)n * (size_t)(bt->max_deg + 1) + (size_t)k];
}

static void bt_free(BernTensor *bt) {
    for (size_t i = 0; i < bt->total; i++) {
        bi_free(&bt->tensor[i]);
    }
    free(bt->tensor);
    bi_free(&bt->base_den);
    size_t cn = (size_t)(bt->max_deg + 1) * (size_t)(bt->max_deg + 1);
    for (size_t i = 0; i < cn; i++) {
        bi_free(&bt->comb[i]);
    }
    free(bt->comb);
}

static void bernstein_scaled_tensor(BernTensor *bt, const Poly *poly, const QInterval *box) {
    int d = poly->n_vars;
    bt->d = d;
    bi_init(&bt->base_den);
    if (poly->len == 0) {
        for (int k = 0; k < d; k++) {
            bt->degs[k] = 0;
            bt->strides[k] = 1;
        }
        bt->total = 1;
        bt->tensor = (BigInt *)xmalloc(sizeof(BigInt));
        bi_init(&bt->tensor[0]);
        bi_set_u64(&bt->base_den, 1);
        bt->max_deg = 0;
        bt->comb = (BigInt *)xmalloc(sizeof(BigInt));
        bi_init(&bt->comb[0]);
        bi_set_u64(&bt->comb[0], 1);
        return;
    }

    BigInt dp;
    bi_init(&dp);
    bi_set_u64(&dp, 1);
    for (int k = 0; k < d; k++) {
        bt->degs[k] = 0;
    }
    for (size_t i = 0; i < poly->len; i++) {
        bi_lcm(&dp, &dp, &poly->terms[i].coef.den);
        for (int k = 0; k < d; k++) {
            if (poly->terms[i].exp[k] > bt->degs[k]) {
                bt->degs[k] = poly->terms[i].exp[k];
            }
        }
    }

    int max_deg = 0;
    for (int k = 0; k < d; k++) {
        if (bt->degs[k] > max_deg) {
            max_deg = bt->degs[k];
        }
    }
    bt->max_deg = max_deg;
    size_t dim_c = (size_t)(max_deg + 1);
    if (dim_c > SIZE_MAX / dim_c || (dim_c * dim_c) > SIZE_MAX / sizeof(BigInt)) {
        die("Bernstein comb table overflow");
    }
    size_t cn = dim_c * dim_c;
    bt->comb = (BigInt *)xmalloc(cn * sizeof(BigInt));
    for (size_t i = 0; i < cn; i++) {
        bi_init(&bt->comb[i]);
    }
    for (int i = 0; i <= max_deg; i++) {
        bi_set_u64(comb_at(bt, i, 0), 1);
        bi_set_u64(comb_at(bt, i, i), 1);
        for (int j = 1; j < i; j++) {
            bi_add(comb_at(bt, i, j), comb_at(bt, i - 1, j - 1), comb_at(bt, i - 1, j));
        }
    }

    bt->strides[d - 1] = 1;
    for (int k = d - 2; k >= 0; k--) {
        size_t factor = (size_t)(bt->degs[k + 1] + 1);
        if (bt->strides[k + 1] > SIZE_MAX / factor) {
            die("Bernstein stride overflow");
        }
        bt->strides[k] = bt->strides[k + 1] * factor;
    }
    size_t factor0 = (size_t)(bt->degs[0] + 1);
    if (bt->strides[0] > SIZE_MAX / factor0 || (bt->strides[0] * factor0) > SIZE_MAX / sizeof(BigInt)) {
        die("Bernstein tensor size overflow");
    }
    bt->total = bt->strides[0] * factor0;
    bt->tensor = (BigInt *)xmalloc(bt->total * sizeof(BigInt));
    for (size_t i = 0; i < bt->total; i++) {
        bi_init(&bt->tensor[i]);
    }

    BigInt scale, prod;
    bi_init(&scale);
    bi_init(&prod);
    for (size_t i = 0; i < poly->len; i++) {
        size_t idx = 0;
        for (int k = 0; k < d; k++) {
            idx += (size_t)poly->terms[i].exp[k] * bt->strides[k];
        }
        bi_divexact(&scale, &dp, &poly->terms[i].coef.den);
        bi_mul(&prod, &poly->terms[i].coef.num, &scale);
        bi_add(&bt->tensor[idx], &bt->tensor[idx], &prod);
    }
    bi_copy(&bt->base_den, &dp);
    bi_free(&dp);

    for (int axis = 0; axis < d; axis++) {
        int m = bt->degs[axis];
        if (m == 0) {
            continue;
        }
        BigInt q, a_int, b_int, w_int, tmp1, tmp2;
        bi_init(&q);
        bi_init(&a_int);
        bi_init(&b_int);
        bi_init(&w_int);
        bi_init(&tmp1);
        bi_init(&tmp2);

        bi_lcm(&q, &box[axis].lo.den, &box[axis].hi.den);
        bi_divexact(&tmp1, &q, &box[axis].lo.den);
        bi_mul(&a_int, &box[axis].lo.num, &tmp1);
        bi_divexact(&tmp1, &q, &box[axis].hi.den);
        bi_mul(&b_int, &box[axis].hi.num, &tmp1);
        bi_sub(&w_int, &b_int, &a_int);

        BigInt *q_pows = (BigInt *)xmalloc((size_t)(m + 1) * sizeof(BigInt));
        BigInt *a_pows = (BigInt *)xmalloc((size_t)(m + 1) * sizeof(BigInt));
        BigInt *w_pows = (BigInt *)xmalloc((size_t)(m + 1) * sizeof(BigInt));
        for (int k = 0; k <= m; k++) {
            bi_init(&q_pows[k]);
            bi_init(&a_pows[k]);
            bi_init(&w_pows[k]);
        }
        bi_set_u64(&q_pows[0], 1);
        bi_set_u64(&a_pows[0], 1);
        bi_set_u64(&w_pows[0], 1);
        for (int k = 1; k <= m; k++) {
            bi_mul(&q_pows[k], &q_pows[k - 1], &q);
            bi_mul(&a_pows[k], &a_pows[k - 1], &a_int);
            bi_mul(&w_pows[k], &w_pows[k - 1], &w_int);
        }
        bi_mul(&bt->base_den, &bt->base_den, &q_pows[m]);

        size_t stride = bt->strides[axis];
        size_t block = stride * (size_t)(m + 1);
        BigInt *next_tensor = (BigInt *)xmalloc(bt->total * sizeof(BigInt));
        for (size_t i = 0; i < bt->total; i++) {
            bi_init(&next_tensor[i]);
        }
        BigInt *ct = (BigInt *)xmalloc((size_t)(m + 1) * sizeof(BigInt));
        for (int k = 0; k <= m; k++) {
            bi_init(&ct[k]);
        }

        for (size_t base = 0; base < bt->total; base += block) {
            for (size_t offset = 0; offset < stride; offset++) {
                for (int s = 0; s <= m; s++) {
                    bi_set_zero(&ct[s]);
                }
                for (int r = 0; r <= m; r++) {
                    const BigInt *cr = &bt->tensor[base + (size_t)r * stride + offset];
                    if (bi_is_zero(cr)) {
                        continue;
                    }
                    bi_mul(&tmp1, cr, &q_pows[m - r]);
                    for (int s = 0; s <= r; s++) {
                        bi_mul(&tmp2, &tmp1, comb_at(bt, r, s));
                        bi_mul(&prod, &tmp2, &a_pows[r - s]);
                        bi_mul(&tmp2, &prod, &w_pows[s]);
                        bi_add(&ct[s], &ct[s], &tmp2);
                    }
                }
                for (int j = 0; j <= m; j++) {
                    BigInt *dst = &next_tensor[base + (size_t)j * stride + offset];
                    bi_set_zero(dst);
                    for (int s = 0; s <= j; s++) {
                        if (!bi_is_zero(&ct[s])) {
                            bi_mul(&tmp1, comb_at(bt, m - s, j - s), &ct[s]);
                            bi_add(dst, dst, &tmp1);
                        }
                    }
                }
            }
        }

        for (int k = 0; k <= m; k++) {
            bi_free(&ct[k]);
            bi_free(&q_pows[k]);
            bi_free(&a_pows[k]);
            bi_free(&w_pows[k]);
        }
        free(ct);
        free(q_pows);
        free(a_pows);
        free(w_pows);
        bi_free(&q);
        bi_free(&a_int);
        bi_free(&b_int);
        bi_free(&w_int);
        bi_free(&tmp1);
        bi_free(&tmp2);

        for (size_t i = 0; i < bt->total; i++) {
            bi_free(&bt->tensor[i]);
        }
        free(bt->tensor);
        bt->tensor = next_tensor;
    }

    bi_free(&scale);
    bi_free(&prod);
}

static int bernstein_sign(const Poly *poly, const QInterval *box) {
    BernTensor bt;
    bernstein_scaled_tensor(&bt, poly, box);
    bool all_pos = true;
    bool all_neg = true;
    for (size_t i = 0; i < bt.total; i++) {
        int s = bt.tensor[i].sign;
        if (s <= 0) {
            all_pos = false;
        }
        if (s >= 0) {
            all_neg = false;
        }
        if (!all_pos && !all_neg) {
            bt_free(&bt);
            return 0;
        }
    }
    bt_free(&bt);
    return all_pos ? 1 : (all_neg ? -1 : 0);
}

static void bernstein_enclosure(QInterval *out, const Poly *poly, const QInterval *box) {
    if (poly->len == 0) {
        bq_set_i64(&out->lo, 0, 1);
        bq_set_i64(&out->hi, 0, 1);
        return;
    }
    BernTensor bt;
    bernstein_scaled_tensor(&bt, poly, box);

    BigInt best_lo_n, best_lo_d, best_hi_n, best_hi_d, c_prod, lhs, rhs, den;
    bi_init(&best_lo_n);
    bi_init(&best_lo_d);
    bi_init(&best_hi_n);
    bi_init(&best_hi_d);
    bi_init(&c_prod);
    bi_init(&lhs);
    bi_init(&rhs);
    bi_init(&den);
    bool have = false;

    for (size_t idx = 0; idx < bt.total; idx++) {
        size_t rem = idx;
        bi_set_u64(&c_prod, 1);
        for (int k = 0; k < bt.d; k++) {
            size_t jk = rem / bt.strides[k];
            rem %= bt.strides[k];
            bi_mul(&c_prod, &c_prod, comb_at(&bt, bt.degs[k], (int)jk));
        }
        const BigInt *val = &bt.tensor[idx];
        if (!have) {
            bi_copy(&best_lo_n, val);
            bi_copy(&best_lo_d, &c_prod);
            bi_copy(&best_hi_n, val);
            bi_copy(&best_hi_d, &c_prod);
            have = true;
        } else {
            bi_mul(&lhs, val, &best_lo_d);
            bi_mul(&rhs, &best_lo_n, &c_prod);
            if (bi_cmp(&lhs, &rhs) < 0) {
                bi_copy(&best_lo_n, val);
                bi_copy(&best_lo_d, &c_prod);
            }
            bi_mul(&lhs, val, &best_hi_d);
            bi_mul(&rhs, &best_hi_n, &c_prod);
            if (bi_cmp(&lhs, &rhs) > 0) {
                bi_copy(&best_hi_n, val);
                bi_copy(&best_hi_d, &c_prod);
            }
        }
    }

    bi_mul(&den, &bt.base_den, &best_lo_d);
    bq_set_bi(&out->lo, &best_lo_n, &den);
    bi_mul(&den, &bt.base_den, &best_hi_d);
    bq_set_bi(&out->hi, &best_hi_n, &den);

    bi_free(&best_lo_n);
    bi_free(&best_lo_d);
    bi_free(&best_hi_n);
    bi_free(&best_hi_d);
    bi_free(&c_prod);
    bi_free(&lhs);
    bi_free(&rhs);
    bi_free(&den);
    bt_free(&bt);
}

/* ============================================================================
 * Polynomial Matrix, Leading Principal Minors, and Exact Congruence Inertia
 * ============================================================================ */

typedef struct {
    int n_vars;
    int dim;
    Poly e[MAX_DIM][MAX_DIM];
} PolyMatrix;

static void pm_init(PolyMatrix *pm, int n_vars, int dim) {
    pm->n_vars = n_vars;
    pm->dim = dim;
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            poly_init(&pm->e[i][j], n_vars);
        }
    }
}

static void pm_free(PolyMatrix *pm) {
    for (int i = 0; i < pm->dim; i++) {
        for (int j = 0; j < pm->dim; j++) {
            poly_free(&pm->e[i][j]);
        }
    }
}

static void poly_dot(Poly *out, int len, const Poly *a, const Poly *b, int n_vars) {
    poly_clear(out);
    out->n_vars = n_vars;
    Poly prod;
    poly_init(&prod, n_vars);
    for (int i = 0; i < len; i++) {
        if (a[i].len > 0 && b[i].len > 0) {
            poly_mul(&prod, &a[i], &b[i]);
            poly_add(out, out, &prod);
        }
    }
    poly_free(&prod);
}

static void leading_minors(Poly *minors_out, const PolyMatrix *pm) {
    int m = pm->n_vars;
    int n = pm->dim;
    Poly p[MAX_DIM + 1], q[MAX_DIM + 1], u[MAX_DIM], v[MAX_DIM], v_next[MAX_DIM], tmp, dtmp;
    for (int i = 0; i <= n; i++) {
        poly_init(&p[i], m);
        poly_init(&q[i], m);
    }
    for (int i = 0; i < n; i++) {
        poly_init(&u[i], m);
        poly_init(&v[i], m);
        poly_init(&v_next[i], m);
    }
    poly_init(&tmp, m);
    poly_init(&dtmp, m);

    poly_set_const_i64(&p[0], m, 1, 1);

    for (int k = 0; k < n; k++) {
        for (int i = 0; i <= k; i++) {
            poly_copy(&q[i], &p[i]);
        }
        poly_clear(&q[k + 1]);
        q[k + 1].n_vars = m;

        for (int j = 0; j <= k; j++) {
            if (pm->e[k][k].len > 0 && p[j].len > 0) {
                poly_mul(&tmp, &pm->e[k][k], &p[j]);
                poly_sub(&q[j + 1], &q[j + 1], &tmp);
            }
        }
        for (int r = 0; r < k; r++) {
            poly_copy(&u[r], &pm->e[r][k]);
            poly_copy(&v[r], &u[r]);
        }
        for (int j = 0; j < k; j++) {
            poly_dot(&dtmp, k, pm->e[k], v, m);
            poly_sub(&q[j + 2], &q[j + 2], &dtmp);
            if (j + 1 < k) {
                for (int r = 0; r < k; r++) {
                    poly_dot(&v_next[r], k, pm->e[r], v, m);
                    poly_mul(&tmp, &p[j + 1], &u[r]);
                    poly_add(&v_next[r], &v_next[r], &tmp);
                }
                for (int r = 0; r < k; r++) {
                    poly_copy(&v[r], &v_next[r]);
                }
            }
        }
        for (int i = 0; i <= k + 1; i++) {
            poly_copy(&p[i], &q[i]);
        }
        if (k % 2 == 0) {
            poly_neg(&minors_out[k], &p[k + 1]);
        } else {
            poly_copy(&minors_out[k], &p[k + 1]);
        }
    }

    for (int i = 0; i <= n; i++) {
        poly_free(&p[i]);
        poly_free(&q[i]);
    }
    for (int i = 0; i < n; i++) {
        poly_free(&u[i]);
        poly_free(&v[i]);
        poly_free(&v_next[i]);
    }
    poly_free(&tmp);
    poly_free(&dtmp);
}

typedef struct {
    int n_pos;
    int n_zero;
    int n_neg;
    bool has_witness;
    int dim;
    BigRat witness[MAX_DIM];
} ModesResult;

static void modes_init(ModesResult *mr, int dim) {
    mr->n_pos = 0;
    mr->n_zero = 0;
    mr->n_neg = 0;
    mr->has_witness = false;
    mr->dim = dim;
    for (int i = 0; i < MAX_DIM; i++) {
        bq_init(&mr->witness[i]);
    }
}

static void modes_free(ModesResult *mr) {
    for (int i = 0; i < MAX_DIM; i++) {
        bq_free(&mr->witness[i]);
    }
}

static void exact_inertia(ModesResult *out, int n, BigRat mat[MAX_DIM][MAX_DIM]) {
    BigRat a[MAX_DIM][MAX_DIM];
    BigRat basis[MAX_DIM][MAX_DIM];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            bq_init(&a[i][j]);
            bq_copy(&a[i][j], &mat[i][j]);
            bq_init(&basis[i][j]);
            bq_set_i64(&basis[i][j], (i == j) ? 1 : 0, 1);
        }
    }

    int pos = 0, neg = 0;
    bool have_neg = false, have_null = false;
    BigRat neg_vec[MAX_DIM], null_vec[MAX_DIM];
    for (int i = 0; i < n; i++) {
        bq_init(&neg_vec[i]);
        bq_init(&null_vec[i]);
    }

    BigRat prod, scale, tmp, two;
    bq_init(&prod);
    bq_init(&scale);
    bq_init(&tmp);
    bq_init(&two);
    bq_set_i64(&two, 2, 1);

    for (int k = 0; k < n; k++) {
        if (bq_is_zero(&a[k][k])) {
            int partner = -1;
            for (int j = k + 1; j < n; j++) {
                if (!bq_is_zero(&a[k][j])) {
                    partner = j;
                    break;
                }
            }
            if (partner < 0) {
                if (!have_null) {
                    have_null = true;
                    for (int c = 0; c < n; c++) {
                        bq_copy(&null_vec[c], &basis[k][c]);
                    }
                }
                continue;
            }
            bq_mul(&prod, &a[k][partner], &a[partner][partner]);
            int sign = (bq_sgn(&prod) >= 0) ? 1 : -1;
            BigRat s_q;
            bq_init(&s_q);
            bq_set_i64(&s_q, sign, 1);

            /* a[k][k] = 2 * sign * a[k][partner] + a[partner][partner] */
            bq_mul(&tmp, &two, &s_q);
            bq_mul(&prod, &tmp, &a[k][partner]);
            bq_add(&a[k][k], &prod, &a[partner][partner]);

            for (int i = k + 1; i < n; i++) {
                bq_mul(&prod, &s_q, &a[partner][i]);
                bq_add(&tmp, &a[k][i], &prod);
                bq_copy(&a[k][i], &tmp);
                bq_copy(&a[i][k], &tmp);
            }
            for (int c = 0; c < n; c++) {
                bq_mul(&prod, &s_q, &basis[partner][c]);
                bq_add(&tmp, &basis[k][c], &prod);
                bq_copy(&basis[k][c], &tmp);
            }
            bq_free(&s_q);
        }

        if (bq_sgn(&a[k][k]) < 0) {
            neg++;
            if (!have_neg) {
                have_neg = true;
                for (int c = 0; c < n; c++) {
                    bq_copy(&neg_vec[c], &basis[k][c]);
                }
            }
        } else {
            pos++;
        }

        for (int i = k + 1; i < n; i++) {
            if (!bq_is_zero(&a[k][i])) {
                bq_div(&scale, &a[k][i], &a[k][k]);
                for (int c = 0; c < n; c++) {
                    bq_mul(&prod, &scale, &basis[k][c]);
                    bq_sub(&tmp, &basis[i][c], &prod);
                    bq_copy(&basis[i][c], &tmp);
                }
                for (int j = i; j < n; j++) {
                    bq_mul(&prod, &scale, &a[k][j]);
                    bq_sub(&tmp, &a[i][j], &prod);
                    bq_copy(&a[i][j], &tmp);
                    bq_copy(&a[j][i], &tmp);
                }
            }
        }
    }

    out->n_pos = pos;
    out->n_zero = n - pos - neg;
    out->n_neg = neg;
    out->dim = n;
    if (have_neg) {
        out->has_witness = true;
        for (int c = 0; c < n; c++) {
            bq_copy(&out->witness[c], &neg_vec[c]);
        }
    } else if (have_null) {
        out->has_witness = true;
        for (int c = 0; c < n; c++) {
            bq_copy(&out->witness[c], &null_vec[c]);
        }
    } else {
        out->has_witness = false;
    }

    for (int i = 0; i < n; i++) {
        bq_free(&neg_vec[i]);
        bq_free(&null_vec[i]);
        for (int j = 0; j < n; j++) {
            bq_free(&a[i][j]);
            bq_free(&basis[i][j]);
        }
    }
    bq_free(&prod);
    bq_free(&scale);
    bq_free(&tmp);
    bq_free(&two);
}

static void quadratic_form(BigRat *out, int n, BigRat mat[MAX_DIM][MAX_DIM], const BigRat *v) {
    bq_set_i64(out, 0, 1);
    BigRat p1, p2, tmp;
    bq_init(&p1);
    bq_init(&p2);
    bq_init(&tmp);
    for (int i = 0; i < n; i++) {
        if (bq_is_zero(&v[i])) {
            continue;
        }
        for (int j = 0; j < n; j++) {
            if (!bq_is_zero(&v[j]) && !bq_is_zero(&mat[i][j])) {
                bq_mul(&p1, &v[i], &mat[i][j]);
                bq_mul(&p2, &p1, &v[j]);
                bq_add(&tmp, out, &p2);
                bq_copy(out, &tmp);
            }
        }
    }
    bq_free(&p1);
    bq_free(&p2);
    bq_free(&tmp);
}

/* ============================================================================
 * Funicular Checkerboard Slab Model & Adaptive Schur-Box Certifier
 * ============================================================================ */

enum ParamId {
    P_DEAD = 0,
    P_LIVE = 1,
    P_RISE = 2,
    P_BENDING = 3,
    P_COLUMN = 4,
    P_TIE = 5,
    P_AXIAL = 6,
    P_SPAN = 7,
    P_PRESTRESS = 8,
    P_COUNT = 9
};

static const char *PARAM_NAMES[P_COUNT] = {
    "dead", "live", "rise", "bending", "column", "tie", "axial", "span", "prestress"
};

typedef struct {
    BigRat params[P_COUNT];
} SlabSpec;

static void slab_init_default(SlabSpec *s) {
    for (int i = 0; i < P_COUNT; i++) {
        bq_init(&s->params[i]);
    }
    bq_set_i64(&s->params[P_SPAN], 9, 1);
    bq_set_i64(&s->params[P_RISE], 57, 200);
    bq_set_i64(&s->params[P_DEAD], 9, 1);
    bq_set_i64(&s->params[P_LIVE], 45, 1);
    bq_set_i64(&s->params[P_BENDING], 2450, 1);
    bq_set_i64(&s->params[P_AXIAL], 6000000, 1);
    bq_set_i64(&s->params[P_TIE], 930000, 1);
    bq_set_i64(&s->params[P_COLUMN], 30000, 1);
    bq_set_i64(&s->params[P_PRESTRESS], 1660, 1);
}

static void slab_free(SlabSpec *s) {
    for (int i = 0; i < P_COUNT; i++) {
        bq_free(&s->params[i]);
    }
}

typedef struct {
    SlabSpec base;
    int n_vars;
    int var_ids[MAX_VARS];
    QInterval bounds[MAX_VARS];
} SlabBox;

static void sbox_init(SlabBox *sb, const SlabSpec *base, int n_vars) {
    for (int i = 0; i < P_COUNT; i++) {
        bq_init(&sb->base.params[i]);
        bq_copy(&sb->base.params[i], &base->params[i]);
    }
    sb->n_vars = n_vars;
    for (int i = 0; i < MAX_VARS; i++) {
        sb->var_ids[i] = -1;
        qiv_init(&sb->bounds[i]);
    }
}

static void sbox_free(SlabBox *sb) {
    slab_free(&sb->base);
    for (int i = 0; i < MAX_VARS; i++) {
        qiv_free(&sb->bounds[i]);
    }
}

typedef struct {
    int n_bays;
    int n_vars;
    PolyMatrix tangent_num;
    Poly tangent_den;
    Poly thrust_nums[4];
    Poly thrust_den;
    Poly tension_nums[4];
    Poly tension_den;
} ClearedModel;

static void cm_init(ClearedModel *cm, int n_vars, int n_bays) {
    cm->n_vars = n_vars;
    cm->n_bays = n_bays;
    pm_init(&cm->tangent_num, n_vars, n_bays);
    poly_init(&cm->tangent_den, n_vars);
    poly_init(&cm->thrust_den, n_vars);
    poly_init(&cm->tension_den, n_vars);
    for (int i = 0; i < 4; i++) {
        poly_init(&cm->thrust_nums[i], n_vars);
        poly_init(&cm->tension_nums[i], n_vars);
    }
}

static void cm_free(ClearedModel *cm) {
    pm_free(&cm->tangent_num);
    poly_free(&cm->tangent_den);
    poly_free(&cm->thrust_den);
    poly_free(&cm->tension_den);
    for (int i = 0; i < 4; i++) {
        poly_free(&cm->thrust_nums[i]);
        poly_free(&cm->tension_nums[i]);
    }
}

static void apply_b_poly(Poly *out, const Poly *x, int n, int n_vars) {
    if (n == 1) {
        poly_clear(&out[0]);
        out[0].n_vars = n_vars;
        return;
    }
    poly_copy(&out[0], &x[0]);
    for (int i = 1; i < n - 1; i++) {
        poly_sub(&out[i], &x[i], &x[i - 1]);
    }
    poly_neg(&out[n - 1], &x[n - 2]);
}

static void tridiag_det_adj(Poly *det_out, Poly adj[3][3], const Poly *alpha, const Poly *gamma, int m, int n_vars) {
    if (m == 0) {
        poly_set_const_i64(det_out, n_vars, 1, 1);
        return;
    }
    Poly d, a2, d2, da, t;
    poly_init(&d, n_vars);
    poly_init(&a2, n_vars);
    poly_init(&d2, n_vars);
    poly_init(&da, n_vars);
    poly_init(&t, n_vars);

    poly_scale_i64(&t, alpha, 2, 1);
    poly_add(&d, &t, gamma);

    if (m == 1) {
        poly_copy(det_out, &d);
        poly_set_const_i64(&adj[0][0], n_vars, 1, 1);
    } else if (m == 2) {
        poly_mul(&d2, &d, &d);
        poly_mul(&a2, alpha, alpha);
        poly_sub(det_out, &d2, &a2);
        poly_copy(&adj[0][0], &d);
        poly_copy(&adj[0][1], alpha);
        poly_copy(&adj[1][0], alpha);
        poly_copy(&adj[1][1], &d);
    } else if (m == 3) {
        poly_mul(&d2, &d, &d);
        poly_mul(&a2, alpha, alpha);
        poly_mul(&da, &d, alpha);
        poly_scale_i64(&t, &a2, 2, 1);
        poly_sub(&t, &d2, &t);
        poly_mul(det_out, &d, &t);

        poly_sub(&t, &d2, &a2);
        poly_copy(&adj[0][0], &t);
        poly_copy(&adj[0][1], &da);
        poly_copy(&adj[0][2], &a2);
        poly_copy(&adj[1][0], &da);
        poly_copy(&adj[1][1], &d2);
        poly_copy(&adj[1][2], &da);
        poly_copy(&adj[2][0], &a2);
        poly_copy(&adj[2][1], &da);
        poly_copy(&adj[2][2], &t);
    } else {
        die("unsupported tridiag dimension");
    }

    poly_free(&d);
    poly_free(&a2);
    poly_free(&d2);
    poly_free(&da);
    poly_free(&t);
}

static void build_cleared_model(ClearedModel *cm, const SlabBox *sb, int n, const int *pat) {
    int m = sb->n_vars;
    cm_init(cm, m, n);

    Poly p[P_COUNT];
    for (int k = 0; k < P_COUNT; k++) {
        poly_init(&p[k], m);
        int found = -1;
        for (int vi = 0; vi < m; vi++) {
            if (sb->var_ids[vi] == k) {
                found = vi;
                break;
            }
        }
        if (found >= 0) {
            poly_set_var(&p[k], m, found);
        } else {
            poly_set_const_q(&p[k], m, &sb->base.params[k]);
        }
    }

    Poly L2, L3, f2, D_arch, beta, g1, t1, t2, t3;
    poly_init(&L2, m);
    poly_init(&L3, m);
    poly_init(&f2, m);
    poly_init(&D_arch, m);
    poly_init(&beta, m);
    poly_init(&g1, m);
    poly_init(&t1, m);
    poly_init(&t2, m);
    poly_init(&t3, m);

    poly_mul(&L2, &p[P_SPAN], &p[P_SPAN]);
    poly_mul(&L3, &L2, &p[P_SPAN]);
    poly_mul(&f2, &p[P_RISE], &p[P_RISE]);

    /* D_arch = 8 f^2 EA + 15 EI */
    poly_mul(&t1, &f2, &p[P_AXIAL]);
    poly_scale_i64(&t1, &t1, 8, 1);
    poly_scale_i64(&t2, &p[P_BENDING], 15, 1);
    poly_add(&D_arch, &t1, &t2);

    /* beta = EAt * D_arch + 15 EI EA */
    poly_mul(&t1, &p[P_TIE], &D_arch);
    poly_mul(&t2, &p[P_BENDING], &p[P_AXIAL]);
    poly_scale_i64(&t2, &t2, 15, 1);
    poly_add(&beta, &t1, &t2);

    /* g1 = col * L * D_arch */
    poly_mul(&t1, &p[P_COLUMN], &p[P_SPAN]);
    poly_mul(&g1, &t1, &D_arch);

    Poly w_vec[4], bt_w[3], bx_num[4], det1;
    for (int i = 0; i < 4; i++) {
        poly_init(&w_vec[i], m);
        poly_init(&bx_num[i], m);
    }
    for (int i = 0; i < 3; i++) {
        poly_init(&bt_w[i], m);
    }
    poly_init(&det1, m);

    for (int i = 0; i < n; i++) {
        if (pat[i]) {
            poly_add(&w_vec[i], &p[P_DEAD], &p[P_LIVE]);
        } else {
            poly_copy(&w_vec[i], &p[P_DEAD]);
        }
    }
    bool all_zero_btw = true;
    for (int i = 0; i < n - 1; i++) {
        poly_sub(&bt_w[i], &w_vec[i], &w_vec[i + 1]);
        if (bt_w[i].len > 0) {
            all_zero_btw = false;
        }
    }

    if (n == 1 || all_zero_btw) {
        poly_set_const_i64(&det1, m, 1, 1);
        for (int i = 0; i < n; i++) {
            poly_clear(&bx_num[i]);
        }
    } else if (n == 3 && poly_eq_neg(&bt_w[0], &bt_w[1])) {
        poly_scale_i64(&t1, &beta, 3, 1);
        poly_add(&det1, &t1, &g1);
        apply_b_poly(bx_num, bt_w, n, m);
    } else if (n == 3 && poly_eq(&bt_w[0], &bt_w[1])) {
        poly_add(&det1, &beta, &g1);
        apply_b_poly(bx_num, bt_w, n, m);
    } else if (n == 4 && poly_eq(&bt_w[0], &bt_w[2])) {
        Poly d_diag, x0, x1, xvec[3];
        poly_init(&d_diag, m);
        poly_init(&x0, m);
        poly_init(&x1, m);
        for (int i = 0; i < 3; i++) {
            poly_init(&xvec[i], m);
        }
        poly_scale_i64(&t1, &beta, 2, 1);
        poly_add(&d_diag, &t1, &g1);
        poly_mul(&t1, &d_diag, &d_diag);
        poly_mul(&t2, &beta, &beta);
        poly_scale_i64(&t2, &t2, 2, 1);
        poly_sub(&det1, &t1, &t2);

        poly_mul(&t1, &d_diag, &bt_w[0]);
        poly_mul(&t2, &beta, &bt_w[1]);
        poly_add(&x0, &t1, &t2);

        poly_scale_i64(&t1, &beta, 2, 1);
        poly_mul(&t1, &t1, &bt_w[0]);
        poly_mul(&t2, &d_diag, &bt_w[1]);
        poly_add(&x1, &t1, &t2);

        poly_copy(&xvec[0], &x0);
        poly_copy(&xvec[1], &x1);
        poly_copy(&xvec[2], &x0);
        apply_b_poly(bx_num, xvec, n, m);

        poly_free(&d_diag);
        poly_free(&x0);
        poly_free(&x1);
        for (int i = 0; i < 3; i++) {
            poly_free(&xvec[i]);
        }
    } else {
        Poly adj1[3][3], mv[3];
        for (int i = 0; i < 3; i++) {
            poly_init(&mv[i], m);
            for (int j = 0; j < 3; j++) {
                poly_init(&adj1[i][j], m);
            }
        }
        tridiag_det_adj(&det1, adj1, &beta, &g1, n - 1, m);
        for (int i = 0; i < n - 1; i++) {
            poly_dot(&mv[i], n - 1, adj1[i], bt_w, m);
        }
        apply_b_poly(bx_num, mv, n, m);
        for (int i = 0; i < 3; i++) {
            poly_free(&mv[i]);
            for (int j = 0; j < 3; j++) {
                poly_free(&adj1[i][j]);
            }
        }
    }

    /* thrust_den = D_arch * det1, feal2 = f * EA * L^2 */
    poly_mul(&cm->thrust_den, &D_arch, &det1);
    Poly feal2, eiea15;
    poly_init(&feal2, m);
    poly_init(&eiea15, m);
    poly_mul(&t1, &p[P_RISE], &p[P_AXIAL]);
    poly_mul(&feal2, &t1, &L2);
    poly_mul(&t1, &p[P_BENDING], &p[P_AXIAL]);
    poly_scale_i64(&eiea15, &t1, 15, 1);

    for (int i = 0; i < n; i++) {
        poly_mul(&t1, &det1, &w_vec[i]);
        poly_mul(&t2, &eiea15, &bx_num[i]);
        poly_sub(&t3, &t1, &t2);
        poly_mul(&cm->thrust_nums[i], &feal2, &t3);
    }

    poly_copy(&cm->tension_den, &det1);
    Poly feal2_eat;
    poly_init(&feal2_eat, m);
    poly_mul(&feal2_eat, &feal2, &p[P_TIE]);
    for (int i = 0; i < n; i++) {
        poly_mul(&t1, &p[P_PRESTRESS], &det1);
        poly_mul(&t2, &feal2_eat, &bx_num[i]);
        poly_add(&cm->tension_nums[i], &t1, &t2);
    }

    /* P_2 = (EA + EAt) B^T B + col * L * I */
    Poly det2, adj2[3][3], ea_eat, col_l;
    poly_init(&det2, m);
    poly_init(&ea_eat, m);
    poly_init(&col_l, m);
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            poly_init(&adj2[i][j], m);
        }
    }
    poly_add(&ea_eat, &p[P_AXIAL], &p[P_TIE]);
    poly_mul(&col_l, &p[P_COLUMN], &p[P_SPAN]);
    tridiag_det_adj(&det2, adj2, &ea_eat, &col_l, n - 1, m);

    bool span_varies = false;
    bool p2_varies = false;
    for (int vi = 0; vi < m; vi++) {
        int vid = sb->var_ids[vi];
        if (vid == P_SPAN) {
            span_varies = true;
        }
        if (vid == P_AXIAL || vid == P_TIE || vid == P_COLUMN || vid == P_SPAN) {
            p2_varies = true;
        }
    }

    Poly det2_factor, l3_factor, l2_for_h;
    poly_init(&det2_factor, m);
    poly_init(&l3_factor, m);
    poly_init(&l2_for_h, m);
    BigRat det2_inv_const, l3_inv_const, l1_inv_const, one_q;
    bq_init(&det2_inv_const);
    bq_init(&l3_inv_const);
    bq_init(&l1_inv_const);
    bq_init(&one_q);
    bq_set_i64(&one_q, 1, 1);

    if (p2_varies) {
        poly_copy(&det2_factor, &det2);
        bq_set_i64(&det2_inv_const, 1, 1);
    } else {
        BigRat zeros[MAX_VARS], d2c;
        for (int k = 0; k < MAX_VARS; k++) {
            bq_init(&zeros[k]);
            bq_set_i64(&zeros[k], 0, 1);
        }
        bq_init(&d2c);
        poly_eval_point(&d2c, &det2, zeros);
        if (bq_sgn(&d2c) <= 0) {
            die("DET2_SIGN");
        }
        bq_div(&det2_inv_const, &one_q, &d2c);
        bq_free(&d2c);
        for (int k = 0; k < MAX_VARS; k++) {
            bq_free(&zeros[k]);
        }
        poly_set_const_i64(&det2_factor, m, 1, 1);
    }

    if (span_varies) {
        poly_copy(&l3_factor, &L3);
        poly_copy(&l2_for_h, &L2);
        bq_set_i64(&l3_inv_const, 1, 1);
        bq_set_i64(&l1_inv_const, 1, 1);
    } else {
        BigRat lv, lv2, lv3;
        bq_init(&lv);
        bq_init(&lv2);
        bq_init(&lv3);
        bq_copy(&lv, &sb->base.params[P_SPAN]);
        bq_mul(&lv2, &lv, &lv);
        bq_mul(&lv3, &lv2, &lv);
        bq_div(&l3_inv_const, &one_q, &lv3);
        bq_div(&l1_inv_const, &one_q, &lv);
        bq_free(&lv);
        bq_free(&lv2);
        bq_free(&lv3);
        poly_set_const_i64(&l3_factor, m, 1, 1);
        poly_set_const_i64(&l2_for_h, m, 1, 1);
    }

    /* tangent_den = thrust_den * det2_factor * l3_factor * 4375 */
    poly_mul(&t1, &cm->thrust_den, &det2_factor);
    poly_mul(&t2, &t1, &l3_factor);
    poly_scale_i64(&cm->tangent_den, &t2, 4375, 1);

    Poly babt[4][4];
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++) {
            poly_init(&babt[j][i], m);
        }
        if (n > 1) {
            Poly ej[4], bt_ej[3], mv[3];
            for (int k = 0; k < n; k++) {
                poly_init(&ej[k], m);
                poly_set_const_i64(&ej[k], m, (k == j) ? 1 : 0, 1);
            }
            for (int k = 0; k < n - 1; k++) {
                poly_init(&bt_ej[k], m);
                poly_sub(&bt_ej[k], &ej[k], &ej[k + 1]);
                poly_init(&mv[k], m);
            }
            for (int k = 0; k < n - 1; k++) {
                poly_dot(&mv[k], n - 1, adj2[k], bt_ej, m);
            }
            apply_b_poly(babt[j], mv, n, m);
            for (int k = 0; k < n; k++) {
                poly_free(&ej[k]);
            }
            for (int k = 0; k < n - 1; k++) {
                poly_free(&bt_ej[k]);
                poly_free(&mv[k]);
            }
        }
    }

    Poly diag_el_num, coup_scale;
    poly_init(&diag_el_num, m);
    poly_init(&coup_scale, m);

    BigRat sc7l3, sc_coup, sc_h, ctmp;
    bq_init(&sc7l3);
    bq_init(&sc_coup);
    bq_init(&sc_h);
    bq_init(&ctmp);

    bq_set_i64(&ctmp, 7, 1);
    bq_mul(&sc7l3, &ctmp, &l3_inv_const);

    poly_scale_i64(&t1, &p[P_BENDING], 30720, 1);
    poly_mul(&t2, &f2, &p[P_AXIAL]);
    poly_scale_i64(&t2, &t2, 16384, 1);
    poly_add(&t3, &t1, &t2);
    poly_scale_q(&diag_el_num, &t3, &sc7l3);

    bq_set_i64(&ctmp, 16384LL * 7LL, 1);
    bq_mul(&sc_coup, &ctmp, &det2_inv_const);
    bq_mul(&sc_coup, &sc_coup, &l3_inv_const);
    poly_mul(&t1, &f2, &p[P_AXIAL]);
    poly_mul(&t2, &t1, &p[P_AXIAL]);
    poly_scale_q(&coup_scale, &t2, &sc_coup);

    bq_set_i64(&ctmp, 4352LL * 5LL, 1);
    bq_mul(&sc_h, &ctmp, &l1_inv_const);

    Poly td_coup, td_d2_diag, d2_l2;
    poly_init(&td_coup, m);
    poly_init(&td_d2_diag, m);
    poly_init(&d2_l2, m);
    poly_mul(&td_coup, &cm->thrust_den, &coup_scale);
    poly_mul(&t1, &cm->thrust_den, &det2_factor);
    poly_mul(&td_d2_diag, &t1, &diag_el_num);
    poly_mul(&d2_l2, &det2_factor, &l2_for_h);

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            poly_mul(&t1, &td_coup, &babt[j][i]);
            poly_neg(&cm->tangent_num.e[i][j], &t1);
            if (i == j) {
                poly_add(&cm->tangent_num.e[i][j], &cm->tangent_num.e[i][j], &td_d2_diag);
                poly_mul(&t2, &d2_l2, &cm->thrust_nums[i]);
                poly_scale_q(&t2, &t2, &sc_h);
                poly_sub(&cm->tangent_num.e[i][j], &cm->tangent_num.e[i][j], &t2);
            }
        }
    }

    poly_free(&td_coup);
    poly_free(&td_d2_diag);
    poly_free(&d2_l2);
    poly_free(&diag_el_num);
    poly_free(&coup_scale);
    bq_free(&sc7l3);
    bq_free(&sc_coup);
    bq_free(&sc_h);
    bq_free(&ctmp);
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++) {
            poly_free(&babt[j][i]);
        }
    }
    poly_free(&det2_factor);
    poly_free(&l3_factor);
    poly_free(&l2_for_h);
    bq_free(&det2_inv_const);
    bq_free(&l3_inv_const);
    bq_free(&l1_inv_const);
    bq_free(&one_q);
    poly_free(&det2);
    poly_free(&ea_eat);
    poly_free(&col_l);
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            poly_free(&adj2[i][j]);
        }
    }
    poly_free(&feal2);
    poly_free(&eiea15);
    poly_free(&feal2_eat);
    poly_free(&det1);
    for (int i = 0; i < 4; i++) {
        poly_free(&w_vec[i]);
        poly_free(&bx_num[i]);
    }
    for (int i = 0; i < 3; i++) {
        poly_free(&bt_w[i]);
    }
    poly_free(&L2);
    poly_free(&L3);
    poly_free(&f2);
    poly_free(&D_arch);
    poly_free(&beta);
    poly_free(&g1);
    poly_free(&t1);
    poly_free(&t2);
    poly_free(&t3);
    for (int k = 0; k < P_COUNT; k++) {
        poly_free(&p[k]);
    }
}

/* ============================================================================
 * Witness & Certificate Data Structures + Adaptive DFS Certifier
 * ============================================================================ */

typedef struct {
    int n_vars;
    int dim;
    BigRat point[MAX_VARS];
    int inertia[3];
    bool has_mode;
    BigRat mode_vector[MAX_DIM];
    bool has_rayleigh;
    BigRat rayleigh;
} PointWitness;

static void pw_init(PointWitness *w) {
    w->n_vars = 0;
    w->dim = 0;
    w->inertia[0] = w->inertia[1] = w->inertia[2] = 0;
    w->has_mode = false;
    w->has_rayleigh = false;
    for (int i = 0; i < MAX_VARS; i++) {
        bq_init(&w->point[i]);
    }
    for (int i = 0; i < MAX_DIM; i++) {
        bq_init(&w->mode_vector[i]);
    }
    bq_init(&w->rayleigh);
}

static void pw_free(PointWitness *w) {
    for (int i = 0; i < MAX_VARS; i++) {
        bq_free(&w->point[i]);
    }
    for (int i = 0; i < MAX_DIM; i++) {
        bq_free(&w->mode_vector[i]);
    }
    bq_free(&w->rayleigh);
}

static void pw_copy(PointWitness *dst, const PointWitness *src) {
    dst->n_vars = src->n_vars;
    dst->dim = src->dim;
    dst->inertia[0] = src->inertia[0];
    dst->inertia[1] = src->inertia[1];
    dst->inertia[2] = src->inertia[2];
    dst->has_mode = src->has_mode;
    dst->has_rayleigh = src->has_rayleigh;
    for (int i = 0; i < MAX_VARS; i++) {
        bq_copy(&dst->point[i], &src->point[i]);
    }
    for (int i = 0; i < MAX_DIM; i++) {
        bq_copy(&dst->mode_vector[i], &src->mode_vector[i]);
    }
    bq_copy(&dst->rayleigh, &src->rayleigh);
}

static void make_witness(PointWitness *out, const PolyMatrix *pm, const BigRat *pt) {
    int n = pm->dim;
    BigRat val[MAX_DIM][MAX_DIM];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            bq_init(&val[i][j]);
            poly_eval_point(&val[i][j], &pm->e[i][j], pt);
        }
    }
    ModesResult mr;
    modes_init(&mr, n);
    exact_inertia(&mr, n, val);

    out->n_vars = pm->n_vars;
    out->dim = n;
    for (int i = 0; i < pm->n_vars; i++) {
        bq_copy(&out->point[i], &pt[i]);
    }
    out->inertia[0] = mr.n_pos;
    out->inertia[1] = mr.n_zero;
    out->inertia[2] = mr.n_neg;
    out->has_mode = mr.has_witness;
    out->has_rayleigh = mr.has_witness;
    if (mr.has_witness) {
        for (int i = 0; i < n; i++) {
            bq_copy(&out->mode_vector[i], &mr.witness[i]);
        }
        quadratic_form(&out->rayleigh, n, val, mr.witness);
    }

    modes_free(&mr);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            bq_free(&val[i][j]);
        }
    }
}

static void inertia_from_minor_signs(int out[3], int n, const int *signs) {
    int pos = 0, neg = 0, prev = 1;
    for (int k = 0; k < n; k++) {
        if (signs[k] == prev) {
            pos++;
        } else {
            neg++;
        }
        prev = signs[k];
    }
    out[0] = pos;
    out[1] = 0;
    out[2] = neg;
}

typedef struct {
    QInterval box[MAX_VARS];
    int depth;
} StackFrame;

static int certify_positive_poly(
    const Poly *poly,
    int n_vars,
    const QInterval *root_box,
    int max_depth,
    int max_boxes,
    BigRat *viol_pt_out
) {
    /* Returns 1=VALID, -1=VIOLATION, 0=UNRESOLVED */
    QInterval rh;
    qiv_init(&rh);
    bernstein_enclosure(&rh, poly, root_box);
    if (bq_sgn(&rh.lo) > 0) {
        qiv_free(&rh);
        return 1;
    }
    qiv_free(&rh);

    /* Probe corners (exact Python order) + midpoint */
    BigRat pt[MAX_VARS], ev;
    for (int k = 0; k < n_vars; k++) {
        bq_init(&pt[k]);
    }
    bq_init(&ev);
    int n_corners = 1 << n_vars;
    for (int mask = 0; mask < n_corners; mask++) {
        for (int k = 0; k < n_vars; k++) {
            bq_copy(&pt[k], ((mask >> k) & 1) ? &root_box[k].hi : &root_box[k].lo);
        }
        poly_eval_point(&ev, poly, pt);
        if (bq_sgn(&ev) <= 0) {
            for (int k = 0; k < n_vars; k++) {
                bq_copy(&viol_pt_out[k], &pt[k]);
                bq_free(&pt[k]);
            }
            bq_free(&ev);
            return -1;
        }
    }
    for (int k = 0; k < n_vars; k++) {
        bq_mid(&pt[k], &root_box[k].lo, &root_box[k].hi);
    }
    poly_eval_point(&ev, poly, pt);
    if (bq_sgn(&ev) <= 0) {
        for (int k = 0; k < n_vars; k++) {
            bq_copy(&viol_pt_out[k], &pt[k]);
            bq_free(&pt[k]);
        }
        bq_free(&ev);
        return -1;
    }

    size_t cap = (size_t)(max_boxes + 64);
    StackFrame *stack = (StackFrame *)xmalloc(cap * sizeof(StackFrame));
    size_t sp = 0;
    for (int k = 0; k < n_vars; k++) {
        qiv_init(&stack[0].box[k]);
        qiv_copy(&stack[0].box[k], &root_box[k]);
    }
    stack[0].depth = 0;
    sp = 1;

    int processed = 0;
    int status = 1;
    while (sp > 0) {
        StackFrame cur = stack[--sp];
        processed++;
        if (bernstein_sign(poly, cur.box) == 1) {
            for (int k = 0; k < n_vars; k++) {
                qiv_free(&cur.box[k]);
            }
            continue;
        }
        for (int k = 0; k < n_vars; k++) {
            bq_mid(&pt[k], &cur.box[k].lo, &cur.box[k].hi);
        }
        poly_eval_point(&ev, poly, pt);
        if (bq_sgn(&ev) <= 0) {
            for (int k = 0; k < n_vars; k++) {
                bq_copy(&viol_pt_out[k], &pt[k]);
                qiv_free(&cur.box[k]);
            }
            status = -1;
            break;
        }
        if (cur.depth >= max_depth || processed + (int)sp >= max_boxes) {
            for (int k = 0; k < n_vars; k++) {
                qiv_free(&cur.box[k]);
            }
            status = 0;
            break;
        }
        int axis = cur.depth % n_vars;
        BigRat mid;
        bq_init(&mid);
        bq_mid(&mid, &cur.box[axis].lo, &cur.box[axis].hi);

        /* Push right then left */
        StackFrame right_f, left_f;
        right_f.depth = cur.depth + 1;
        left_f.depth = cur.depth + 1;
        for (int k = 0; k < n_vars; k++) {
            qiv_init(&right_f.box[k]);
            qiv_init(&left_f.box[k]);
            qiv_copy(&right_f.box[k], &cur.box[k]);
            qiv_copy(&left_f.box[k], &cur.box[k]);
        }
        bq_copy(&right_f.box[axis].lo, &mid);
        bq_copy(&left_f.box[axis].hi, &mid);
        bq_free(&mid);
        for (int k = 0; k < n_vars; k++) {
            qiv_free(&cur.box[k]);
        }
        if (sp + 2 > cap) {
            cap *= 2;
            stack = (StackFrame *)xrealloc(stack, cap * sizeof(StackFrame));
        }
        stack[sp++] = right_f;
        stack[sp++] = left_f;
    }

    while (sp > 0) {
        StackFrame rem = stack[--sp];
        for (int k = 0; k < n_vars; k++) {
            qiv_free(&rem.box[k]);
        }
    }
    free(stack);
    for (int k = 0; k < n_vars; k++) {
        bq_free(&pt[k]);
    }
    bq_free(&ev);
    return status;
}

typedef struct {
    const char *id;
    int pattern[4];
    int n_bays;
    int n_vars;
    int var_ids[MAX_VARS];
    QInterval bounds[MAX_VARS];
    const char *method;
    const char *status;
    bool domain_valid;
    bool has_cert_inertia;
    int cert_inertia[3];
    bool has_wall_inertias;
    int wall_inertias[3][3];
    int certified_subboxes;
    int unresolved_subboxes;
    int max_depth_reached;
    int n_extrema;
    QInterval root_extrema[4];
    int n_witnesses;
    PointWitness witnesses[8];
} CertResult;

static void cert_init(CertResult *c) {
    memset(c, 0, sizeof(*c));
    for (int i = 0; i < MAX_VARS; i++) {
        qiv_init(&c->bounds[i]);
    }
    for (int i = 0; i < 4; i++) {
        qiv_init(&c->root_extrema[i]);
    }
    for (int i = 0; i < 8; i++) {
        pw_init(&c->witnesses[i]);
    }
}

static void cert_free(CertResult *c) {
    for (int i = 0; i < MAX_VARS; i++) {
        qiv_free(&c->bounds[i]);
    }
    for (int i = 0; i < 4; i++) {
        qiv_free(&c->root_extrema[i]);
    }
    for (int i = 0; i < 8; i++) {
        pw_free(&c->witnesses[i]);
    }
}

static int cmp_inertia(const int a[3], const int b[3]) {
    for (int i = 0; i < 3; i++) {
        if (a[i] != b[i]) {
            return (a[i] < b[i]) ? -1 : 1;
        }
    }
    return 0;
}

static void add_observed(PointWitness *obs, int *n_obs, const PointWitness *w) {
    for (int i = 0; i < *n_obs; i++) {
        if (cmp_inertia(obs[i].inertia, w->inertia) == 0) {
            return;
        }
    }
    if (*n_obs >= 8) {
        die("obs witness capacity exceeded");
    }
    pw_copy(&obs[*n_obs], w);
    (*n_obs)++;
}

static void sort_observed(PointWitness *obs, int n_obs) {
    for (int i = 0; i < n_obs; i++) {
        for (int j = i + 1; j < n_obs; j++) {
            if (cmp_inertia(obs[j].inertia, obs[i].inertia) < 0) {
                PointWitness tmp;
                pw_init(&tmp);
                pw_copy(&tmp, &obs[i]);
                pw_copy(&obs[i], &obs[j]);
                pw_copy(&obs[j], &tmp);
                pw_free(&tmp);
            }
        }
    }
}

static void certify_slab_box_c(
    CertResult *out,
    const char *id,
    const SlabBox *sb,
    int n_bays,
    const int *pat,
    bool has_wall,
    const BigRat *wall_q,
    int max_depth,
    int max_boxes
) {
    cert_init(out);
    out->id = id;
    out->n_bays = n_bays;
    out->n_vars = sb->n_vars;
    for (int i = 0; i < n_bays; i++) {
        out->pattern[i] = pat[i];
    }
    for (int i = 0; i < sb->n_vars; i++) {
        out->var_ids[i] = sb->var_ids[i];
        qiv_copy(&out->bounds[i], &sb->bounds[i]);
    }

    ClearedModel cm;
    build_cleared_model(&cm, sb, n_bays, pat);

    BigRat viol_pt[MAX_VARS];
    for (int k = 0; k < MAX_VARS; k++) {
        bq_init(&viol_pt[k]);
    }

    /* 1. Denominator and domain positivity checks */
    const Poly *den_checks[3] = {&cm.tangent_den, &cm.thrust_den, &cm.tension_den};
    for (int i = 0; i < 3; i++) {
        if (certify_positive_poly(den_checks[i], sb->n_vars, sb->bounds, max_depth, max_boxes, viol_pt) != 1) {
            die("DENOM_NOT_POSITIVE");
        }
    }

    for (int pass = 0; pass < 2; pass++) {
        const Poly *arr = (pass == 0) ? cm.thrust_nums : cm.tension_nums;
        for (int i = 0; i < n_bays; i++) {
            int st = certify_positive_poly(&arr[i], sb->n_vars, sb->bounds, max_depth, max_boxes, viol_pt);
            if (st == -1) {
                out->method = "schur_box";
                out->status = "DOMAIN_VIOLATION";
                out->domain_valid = false;
                out->unresolved_subboxes = 1;
                out->n_witnesses = 1;
                out->witnesses[0].n_vars = sb->n_vars;
                out->witnesses[0].dim = n_bays;
                for (int k = 0; k < sb->n_vars; k++) {
                    bq_copy(&out->witnesses[0].point[k], &viol_pt[k]);
                }
                for (int k = 0; k < MAX_VARS; k++) {
                    bq_free(&viol_pt[k]);
                }
                cm_free(&cm);
                return;
            }
            if (st != 1) {
                die("UNRESOLVED_DOMAIN unexpected");
            }
        }
    }
    for (int k = 0; k < MAX_VARS; k++) {
        bq_free(&viol_pt[k]);
    }
    out->domain_valid = true;

    Poly minors[4];
    for (int i = 0; i < n_bays; i++) {
        poly_init(&minors[i], sb->n_vars);
    }
    leading_minors(minors, &cm.tangent_num);

    /* 2. Wall crossing mode */
    if (has_wall) {
        if (bq_cmp(wall_q, &sb->bounds[0].lo) <= 0 || bq_cmp(wall_q, &sb->bounds[0].hi) >= 0) {
            die("SCHUR_WALL_RANGE");
        }
        out->method = "schur_wall";
        out->status = "CERTIFIED_WALL_CROSSING";
        out->n_extrema = n_bays;
        int signs[4] = {0};
        for (int k = 0; k < n_bays; k++) {
            Poly target;
            poly_init(&target, sb->n_vars);
            if (k == n_bays - 1) {
                poly_divide_wall_x0(&target, &minors[k], wall_q);
            } else {
                poly_copy(&target, &minors[k]);
            }
            bernstein_enclosure(&out->root_extrema[k], &target, sb->bounds);
            if (qiv_contains_zero(&out->root_extrema[k])) {
                die("SCHUR_INCONCLUSIVE on wall");
            }
            signs[k] = (bq_sgn(&out->root_extrema[k].lo) > 0) ? 1 : -1;
            poly_free(&target);
        }
        int pos = 0, neg = 0, prev = 1;
        for (int k = 0; k < n_bays - 1; k++) {
            if (signs[k] == prev) {
                pos++;
            } else {
                neg++;
            }
            prev = signs[k];
        }
        int final_sign = signs[n_bays - 1];
        int pos_side[3] = {pos + 1, 0, neg};
        int neg_side[3] = {pos, 0, neg + 1};
        out->has_wall_inertias = true;
        for (int c = 0; c < 3; c++) {
            out->wall_inertias[0][c] = (final_sign == prev) ? neg_side[c] : pos_side[c];
            out->wall_inertias[1][c] = (c == 0) ? pos : ((c == 1) ? 1 : neg);
            out->wall_inertias[2][c] = (final_sign == prev) ? pos_side[c] : neg_side[c];
        }
        out->certified_subboxes = 1;
        out->unresolved_subboxes = 0;
        out->max_depth_reached = 0;

        BigRat wpt[MAX_VARS];
        for (int k = 0; k < sb->n_vars; k++) {
            bq_init(&wpt[k]);
            if (k == 0) {
                bq_copy(&wpt[k], wall_q);
            } else {
                bq_mid(&wpt[k], &sb->bounds[k].lo, &sb->bounds[k].hi);
            }
        }
        make_witness(&out->witnesses[0], &cm.tangent_num, wpt);
        if (cmp_inertia(out->witnesses[0].inertia, out->wall_inertias[1]) != 0) {
            die("WALL_WITNESS_MISMATCH");
        }
        out->n_witnesses = 1;
        for (int k = 0; k < sb->n_vars; k++) {
            bq_free(&wpt[k]);
        }
        for (int i = 0; i < n_bays; i++) {
            poly_free(&minors[i]);
        }
        cm_free(&cm);
        return;
    }

    /* 3. Adaptive exact Schur-box certification */
    out->method = "schur_box";
    out->n_extrema = n_bays;
    int root_signs[4] = {0};
    bool all_nonzero = true;
    for (int k = 0; k < n_bays; k++) {
        bernstein_enclosure(&out->root_extrema[k], &minors[k], sb->bounds);
        if (bq_sgn(&out->root_extrema[k].lo) > 0) {
            root_signs[k] = 1;
        } else if (bq_sgn(&out->root_extrema[k].hi) < 0) {
            root_signs[k] = -1;
        } else {
            root_signs[k] = 0;
            all_nonzero = false;
        }
    }

    if (all_nonzero) {
        int in_triple[3];
        inertia_from_minor_signs(in_triple, n_bays, root_signs);
        BigRat mid[MAX_VARS];
        for (int k = 0; k < sb->n_vars; k++) {
            bq_init(&mid[k]);
            bq_mid(&mid[k], &sb->bounds[k].lo, &sb->bounds[k].hi);
        }
        make_witness(&out->witnesses[0], &cm.tangent_num, mid);
        if (cmp_inertia(out->witnesses[0].inertia, in_triple) != 0) {
            die("SCHUR_MID_MISMATCH");
        }
        out->n_witnesses = 1;
        out->has_cert_inertia = true;
        for (int c = 0; c < 3; c++) {
            out->cert_inertia[c] = in_triple[c];
        }
        out->status = (in_triple[0] == n_bays) ? "CERTIFIED_POSITIVE_DEFINITE" : "CERTIFIED_CONSTANT_INDEFINITE";
        out->certified_subboxes = 1;
        out->unresolved_subboxes = 0;
        out->max_depth_reached = 0;
        for (int k = 0; k < sb->n_vars; k++) {
            bq_free(&mid[k]);
        }
        for (int i = 0; i < n_bays; i++) {
            poly_free(&minors[i]);
        }
        cm_free(&cm);
        return;
    }

    PointWitness obs[8];
    for (int i = 0; i < 8; i++) {
        pw_init(&obs[i]);
    }
    int n_obs = 0;

    if (max_depth > 0) {
        BigRat pt[MAX_VARS];
        for (int k = 0; k < sb->n_vars; k++) {
            bq_init(&pt[k]);
        }
        int n_corners = 1 << sb->n_vars;
        PointWitness w;
        pw_init(&w);
        bool hit_bif = false;
        for (int idx = 0; idx <= n_corners; idx++) {
            if (idx < n_corners) {
                for (int k = 0; k < sb->n_vars; k++) {
                    bq_copy(&pt[k], ((idx >> k) & 1) ? &sb->bounds[k].hi : &sb->bounds[k].lo);
                }
            } else {
                for (int k = 0; k < sb->n_vars; k++) {
                    bq_mid(&pt[k], &sb->bounds[k].lo, &sb->bounds[k].hi);
                }
            }
            make_witness(&w, &cm.tangent_num, pt);
            add_observed(obs, &n_obs, &w);
            if (n_obs > 1 || w.inertia[1] > 0) {
                hit_bif = true;
                break;
            }
        }
        pw_free(&w);
        for (int k = 0; k < sb->n_vars; k++) {
            bq_free(&pt[k]);
        }
        if (hit_bif) {
            sort_observed(obs, n_obs);
            out->status = "BIFURCATION_WITNESS";
            out->certified_subboxes = 0;
            out->unresolved_subboxes = 1;
            out->max_depth_reached = 0;
            out->n_witnesses = n_obs;
            for (int i = 0; i < n_obs; i++) {
                pw_copy(&out->witnesses[i], &obs[i]);
            }
            for (int i = 0; i < 8; i++) {
                pw_free(&obs[i]);
            }
            for (int i = 0; i < n_bays; i++) {
                poly_free(&minors[i]);
            }
            cm_free(&cm);
            return;
        }
    }

    size_t cap = (size_t)(max_boxes + 64);
    StackFrame *stack = (StackFrame *)xmalloc(cap * sizeof(StackFrame));
    for (int k = 0; k < sb->n_vars; k++) {
        qiv_init(&stack[0].box[k]);
        qiv_copy(&stack[0].box[k], &sb->bounds[k]);
    }
    stack[0].depth = 0;
    size_t sp = 1;

    int cert_count = 0, unres_count = 0, max_depth_seen = 0, processed = 0;
    bool have_cert_in = false;
    int cert_in_val[3] = {0, 0, 0};
    bool multi_cert_in = false;
    bool early_bif = false;

    while (sp > 0) {
        StackFrame cur = stack[--sp];
        if (cur.depth > max_depth_seen) {
            max_depth_seen = cur.depth;
        }
        processed++;

        int signs[4] = {0};
        bool ok = true;
        for (int k = 0; k < n_bays; k++) {
            signs[k] = bernstein_sign(&minors[k], cur.box);
            if (signs[k] == 0) {
                ok = false;
            }
        }
        if (ok) {
            int in_t[3];
            inertia_from_minor_signs(in_t, n_bays, signs);
            if (!have_cert_in) {
                have_cert_in = true;
                for (int c = 0; c < 3; c++) {
                    cert_in_val[c] = in_t[c];
                }
            } else if (cmp_inertia(cert_in_val, in_t) != 0) {
                multi_cert_in = true;
            }
            cert_count++;
            bool seen = false;
            for (int i = 0; i < n_obs; i++) {
                if (cmp_inertia(obs[i].inertia, in_t) == 0) {
                    seen = true;
                    break;
                }
            }
            if (!seen) {
                BigRat mid[MAX_VARS];
                for (int k = 0; k < sb->n_vars; k++) {
                    bq_init(&mid[k]);
                    bq_mid(&mid[k], &cur.box[k].lo, &cur.box[k].hi);
                }
                PointWitness w;
                pw_init(&w);
                make_witness(&w, &cm.tangent_num, mid);
                if (cmp_inertia(w.inertia, in_t) != 0) {
                    die("SCHUR_SUB_MISMATCH");
                }
                add_observed(obs, &n_obs, &w);
                pw_free(&w);
                for (int k = 0; k < sb->n_vars; k++) {
                    bq_free(&mid[k]);
                }
            }
            for (int k = 0; k < sb->n_vars; k++) {
                qiv_free(&cur.box[k]);
            }
            if (n_obs > 1) {
                unres_count += (int)sp;
                early_bif = true;
                break;
            }
            continue;
        }

        if (cur.depth > 0) {
            BigRat mid[MAX_VARS];
            for (int k = 0; k < sb->n_vars; k++) {
                bq_init(&mid[k]);
                bq_mid(&mid[k], &cur.box[k].lo, &cur.box[k].hi);
            }
            PointWitness w;
            pw_init(&w);
            make_witness(&w, &cm.tangent_num, mid);
            add_observed(obs, &n_obs, &w);
            bool hit = (n_obs > 1 || w.inertia[1] > 0);
            pw_free(&w);
            for (int k = 0; k < sb->n_vars; k++) {
                bq_free(&mid[k]);
            }
            if (hit) {
                for (int k = 0; k < sb->n_vars; k++) {
                    qiv_free(&cur.box[k]);
                }
                unres_count += (int)sp + 1;
                early_bif = true;
                break;
            }
        }

        if (cur.depth >= max_depth || processed + (int)sp >= max_boxes) {
            unres_count++;
            for (int k = 0; k < sb->n_vars; k++) {
                qiv_free(&cur.box[k]);
            }
            continue;
        }

        int axis = cur.depth % sb->n_vars;
        BigRat mid;
        bq_init(&mid);
        bq_mid(&mid, &cur.box[axis].lo, &cur.box[axis].hi);

        StackFrame right_f, left_f;
        right_f.depth = cur.depth + 1;
        left_f.depth = cur.depth + 1;
        for (int k = 0; k < sb->n_vars; k++) {
            qiv_init(&right_f.box[k]);
            qiv_init(&left_f.box[k]);
            qiv_copy(&right_f.box[k], &cur.box[k]);
            qiv_copy(&left_f.box[k], &cur.box[k]);
        }
        bq_copy(&right_f.box[axis].lo, &mid);
        bq_copy(&left_f.box[axis].hi, &mid);
        bq_free(&mid);
        for (int k = 0; k < sb->n_vars; k++) {
            qiv_free(&cur.box[k]);
        }
        if (sp + 2 > cap) {
            cap *= 2;
            stack = (StackFrame *)xrealloc(stack, cap * sizeof(StackFrame));
        }
        stack[sp++] = right_f;
        stack[sp++] = left_f;
    }

    while (sp > 0) {
        StackFrame rem = stack[--sp];
        for (int k = 0; k < sb->n_vars; k++) {
            qiv_free(&rem.box[k]);
        }
    }
    free(stack);

    sort_observed(obs, n_obs);
    out->certified_subboxes = cert_count;
    out->unresolved_subboxes = unres_count;
    out->max_depth_reached = max_depth_seen;
    out->n_witnesses = n_obs;
    for (int i = 0; i < n_obs; i++) {
        pw_copy(&out->witnesses[i], &obs[i]);
    }

    bool any_null = false;
    for (int i = 0; i < n_obs; i++) {
        if (obs[i].inertia[1] > 0) {
            any_null = true;
        }
    }

    if (early_bif || n_obs > 1 || any_null) {
        out->status = "BIFURCATION_WITNESS";
    } else if (unres_count == 0 && have_cert_in && !multi_cert_in) {
        out->has_cert_inertia = true;
        for (int c = 0; c < 3; c++) {
            out->cert_inertia[c] = cert_in_val[c];
        }
        out->status = (cert_in_val[0] == n_bays) ? "CERTIFIED_POSITIVE_DEFINITE" : "CERTIFIED_CONSTANT_INDEFINITE";
    } else {
        out->status = "UNRESOLVED";
    }

    for (int i = 0; i < 8; i++) {
        pw_free(&obs[i]);
    }
    for (int i = 0; i < n_bays; i++) {
        poly_free(&minors[i]);
    }
    cm_free(&cm);
}

/* ============================================================================
 * Canonical JSON Printers (keys strictly ASCII-sorted to match Python json.dumps)
 * ============================================================================ */

static void print_int_array(FILE *fp, const int *arr, int len) {
    fputc('[', fp);
    for (int i = 0; i < len; i++) {
        if (i) {
            fputc(',', fp);
        }
        fprintf(fp, "%d", arr[i]);
    }
    fputc(']', fp);
}

static void print_cert_json(FILE *fp, const CertResult *c) {
    /* Keys sorted:
       bounds, certified_inertia, certified_subboxes, domain_valid, id,
       max_depth_reached, method, pattern, root_minor_extrema, status,
       unresolved_subboxes, var_names, wall_inertias, witnesses
    */
    fputs("{\"bounds\":[", fp);
    for (int i = 0; i < c->n_vars; i++) {
        if (i) {
            fputc(',', fp);
        }
        fputc('[', fp);
        bq_print_json(fp, &c->bounds[i].lo);
        fputc(',', fp);
        bq_print_json(fp, &c->bounds[i].hi);
        fputc(']', fp);
    }
    fputs("],\"certified_inertia\":", fp);
    if (c->has_cert_inertia) {
        print_int_array(fp, c->cert_inertia, 3);
    } else {
        fputs("null", fp);
    }
    fprintf(fp, ",\"certified_subboxes\":%d,\"domain_valid\":%s,\"id\":\"%s\",\"max_depth_reached\":%d,\"method\":\"%s\",\"pattern\":",
            c->certified_subboxes,
            c->domain_valid ? "true" : "false",
            c->id,
            c->max_depth_reached,
            c->method);
    print_int_array(fp, c->pattern, c->n_bays);
    fputs(",\"root_minor_extrema\":[", fp);
    for (int i = 0; i < c->n_extrema; i++) {
        if (i) {
            fputc(',', fp);
        }
        fputc('[', fp);
        bq_print_json(fp, &c->root_extrema[i].lo);
        fputc(',', fp);
        bq_print_json(fp, &c->root_extrema[i].hi);
        fputc(']', fp);
    }
    fprintf(fp, "],\"status\":\"%s\",\"unresolved_subboxes\":%d,\"var_names\":[",
            c->status, c->unresolved_subboxes);
    for (int i = 0; i < c->n_vars; i++) {
        if (i) {
            fputc(',', fp);
        }
        fprintf(fp, "\"%s\"", PARAM_NAMES[c->var_ids[i]]);
    }
    fputs("],\"wall_inertias\":", fp);
    if (c->has_wall_inertias) {
        fputc('[', fp);
        for (int i = 0; i < 3; i++) {
            if (i) {
                fputc(',', fp);
            }
            print_int_array(fp, c->wall_inertias[i], 3);
        }
        fputc(']', fp);
    } else {
        fputs("null", fp);
    }
    fputs(",\"witnesses\":[", fp);
    for (int i = 0; i < c->n_witnesses; i++) {
        if (i) {
            fputc(',', fp);
        }
        const PointWitness *w = &c->witnesses[i];
        /* Witness keys sorted: cleared_rayleigh_form, inertia, mode_vector, point */
        fputs("{\"cleared_rayleigh_form\":", fp);
        if (w->has_rayleigh) {
            bq_print_json(fp, &w->rayleigh);
        } else {
            fputs("null", fp);
        }
        fputs(",\"inertia\":", fp);
        print_int_array(fp, w->inertia, 3);
        fputs(",\"mode_vector\":", fp);
        if (w->has_mode) {
            fputc('[', fp);
            for (int k = 0; k < w->dim; k++) {
                if (k) {
                    fputc(',', fp);
                }
                bq_print_json(fp, &w->mode_vector[k]);
            }
            fputc(']', fp);
        } else {
            fputs("null", fp);
        }
        fputs(",\"point\":[", fp);
        for (int k = 0; k < w->n_vars; k++) {
            if (k) {
                fputc(',', fp);
            }
            bq_print_json(fp, &w->point[k]);
        }
        fputs("]}", fp);
    }
    fputs("]}", fp);
}

/* ============================================================================
 * Point Evaluation for Near-Singular Boundary Traps + Sylvester Congruence Null
 * ============================================================================ */

static void print_boundary_trap_json(
    FILE *fp,
    const char *id,
    int64_t rise_n, int64_t rise_d,
    int64_t dead_n, int64_t dead_d
) {
    SlabSpec sp;
    slab_init_default(&sp);
    bq_set_i64(&sp.params[P_RISE], rise_n, rise_d);
    bq_set_i64(&sp.params[P_DEAD], dead_n, dead_d);
    bq_set_i64(&sp.params[P_LIVE], 2, 1);
    bq_set_i64(&sp.params[P_TIE], 900000, 1);
    bq_set_i64(&sp.params[P_COLUMN], 100000, 1);

    /* Build 1-var dummy model on live and evaluate at live = 2 to obtain exact K = P / Delta */
    SlabBox sb;
    sbox_init(&sb, &sp, 1);
    sb.var_ids[0] = P_LIVE;
    bq_set_i64(&sb.bounds[0].lo, 1, 1);
    bq_set_i64(&sb.bounds[0].hi, 3, 1);

    int pat[4] = {1, 0, 1, 0};
    ClearedModel cm;
    build_cleared_model(&cm, &sb, 4, pat);

    BigRat pt[1], den, num;
    bq_init(&pt[0]);
    bq_init(&den);
    bq_init(&num);
    bq_set_i64(&pt[0], 2, 1);
    poly_eval_point(&den, &cm.tangent_den, pt);

    BigRat kmat[MAX_DIM][MAX_DIM];
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            bq_init(&kmat[i][j]);
            poly_eval_point(&num, &cm.tangent_num.e[i][j], pt);
            bq_div(&kmat[i][j], &num, &den);
        }
    }

    ModesResult mr;
    modes_init(&mr, 4);
    exact_inertia(&mr, 4, kmat);

    BigRat energy;
    bq_init(&energy);
    if (mr.has_witness) {
        quadratic_form(&energy, 4, kmat, mr.witness);
    }

    /* Keys sorted: dead, exact_inertia, id, mode_vector, pattern, rayleigh_form, rise */
    fputs("{\"dead\":", fp);
    bq_print_json(fp, &sp.params[P_DEAD]);
    fputs(",\"exact_inertia\":", fp);
    int in_arr[3] = {mr.n_pos, mr.n_zero, mr.n_neg};
    print_int_array(fp, in_arr, 3);
    fprintf(fp, ",\"id\":\"%s\",\"mode_vector\":", id);
    if (mr.has_witness) {
        fputc('[', fp);
        for (int i = 0; i < 4; i++) {
            if (i) {
                fputc(',', fp);
            }
            bq_print_json(fp, &mr.witness[i]);
        }
        fputc(']', fp);
    } else {
        fputs("null", fp);
    }
    fputs(",\"pattern\":[1,0,1,0],\"rayleigh_form\":", fp);
    if (mr.has_witness) {
        bq_print_json(fp, &energy);
    } else {
        fputs("null", fp);
    }
    fputs(",\"rise\":", fp);
    bq_print_json(fp, &sp.params[P_RISE]);
    fputc('}', fp);

    bq_free(&energy);
    modes_free(&mr);
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            bq_free(&kmat[i][j]);
        }
    }
    bq_free(&pt[0]);
    bq_free(&den);
    bq_free(&num);
    cm_free(&cm);
    sbox_free(&sb);
    slab_free(&sp);
}

static uint64_t lcg_next(uint64_t *state) {
    *state = (*state) * 6364136223846793005ULL + 1442695040888963407ULL;
    return ((*state) >> 33) & 0x7FFFFFFFULL;
}

static int signed_small(uint64_t *state, int bound) {
    uint64_t raw = lcg_next(state);
    return (int)(raw % (uint64_t)(2 * bound + 1)) - bound;
}

static void print_sylvester_null_json(FILE *fp, int n_trials, uint64_t seed) {
    uint64_t state = seed;
    const char *kinds[4] = {"indefinite", "spd", "zero_pivot", "singular"};

    /* Keys sorted: all_invariant, n_trials, seed, trials */
    fprintf(fp, "{\"all_invariant\":true,\"n_trials\":%d,\"seed\":%" PRIu64 ",\"trials\":[", n_trials, seed);

    for (int t = 0; t < n_trials; t++) {
        if (t) {
            fputc(',', fp);
        }
        int dim = 2 + (t % 4);
        int kind = t % 4;
        int64_t h_int[MAX_DIM][MAX_DIM] = {{0}};
        if (kind == 1) {
            int64_t a_int[MAX_DIM][MAX_DIM] = {{0}};
            for (int i = 0; i < dim; i++) {
                for (int j = 0; j < dim; j++) {
                    a_int[i][j] = signed_small(&state, 3);
                }
            }
            for (int i = 0; i < dim; i++) {
                for (int j = i; j < dim; j++) {
                    int64_t s = (i == j) ? 1 : 0;
                    for (int k = 0; k < dim; k++) {
                        s += a_int[k][i] * a_int[k][j];
                    }
                    h_int[i][j] = h_int[j][i] = s;
                }
            }
        } else if (kind == 3) {
            for (int r = 0; r < dim - 1; r++) {
                int64_t vec[MAX_DIM] = {0};
                for (int i = 0; i < dim; i++) {
                    vec[i] = signed_small(&state, 3);
                }
                int64_t sgn = (r % 2 == 0) ? 1 : -1;
                for (int i = 0; i < dim; i++) {
                    for (int j = i; j < dim; j++) {
                        h_int[i][j] += sgn * vec[i] * vec[j];
                        h_int[j][i] = h_int[i][j];
                    }
                }
            }
        } else {
            for (int i = 0; i < dim; i++) {
                for (int j = i; j < dim; j++) {
                    int64_t v = signed_small(&state, 5);
                    h_int[i][j] = h_int[j][i] = v;
                }
            }
            if (kind == 2) {
                h_int[0][0] = 0;
                if (h_int[0][1] == 0) {
                    h_int[0][1] = h_int[1][0] = 3;
                }
            }
        }

        int64_t l_int[MAX_DIM][MAX_DIM] = {{0}};
        int64_t u_int[MAX_DIM][MAX_DIM] = {{0}};
        int64_t p_int[MAX_DIM][MAX_DIM] = {{0}};
        for (int i = 0; i < dim; i++) {
            l_int[i][i] = 1;
            u_int[i][i] = 1;
            for (int j = 0; j < i; j++) {
                l_int[i][j] = signed_small(&state, 2);
            }
            for (int j = i + 1; j < dim; j++) {
                u_int[i][j] = signed_small(&state, 2);
            }
        }
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) {
                int64_t s = 0;
                for (int k = 0; k < dim; k++) {
                    s += l_int[i][k] * u_int[k][j];
                }
                p_int[i][j] = s;
            }
        }

        int64_t hp[MAX_DIM][MAX_DIM] = {{0}};
        int64_t pthp[MAX_DIM][MAX_DIM] = {{0}};
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) {
                int64_t s = 0;
                for (int k = 0; k < dim; k++) {
                    s += h_int[i][k] * p_int[k][j];
                }
                hp[i][j] = s;
            }
        }
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) {
                int64_t s = 0;
                for (int k = 0; k < dim; k++) {
                    s += p_int[k][i] * hp[k][j];
                }
                pthp[i][j] = s;
            }
        }

        BigRat hq[MAX_DIM][MAX_DIM], cq[MAX_DIM][MAX_DIM];
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) {
                bq_init(&hq[i][j]);
                bq_set_i64(&hq[i][j], h_int[i][j], 1);
                bq_init(&cq[i][j]);
                bq_set_i64(&cq[i][j], pthp[i][j], 1);
            }
        }
        ModesResult mh, mc;
        modes_init(&mh, dim);
        modes_init(&mc, dim);
        exact_inertia(&mh, dim, hq);
        exact_inertia(&mc, dim, cq);

        bool match = (mh.n_pos == mc.n_pos && mh.n_zero == mc.n_zero && mh.n_neg == mc.n_neg);
        if (!match) {
            die("SYLVESTER_VIOLATION in C11 oracle");
        }
        int ih[3] = {mh.n_pos, mh.n_zero, mh.n_neg};
        int ic[3] = {mc.n_pos, mc.n_zero, mc.n_neg};

        /* Trial keys sorted: dim, inertia_H, inertia_PtHP, invariant, kind, trial */
        fprintf(fp, "{\"dim\":%d,\"inertia_H\":", dim);
        print_int_array(fp, ih, 3);
        fputs(",\"inertia_PtHP\":", fp);
        print_int_array(fp, ic, 3);
        fprintf(fp, ",\"invariant\":true,\"kind\":\"%s\",\"trial\":%d}", kinds[kind], t);

        modes_free(&mh);
        modes_free(&mc);
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) {
                bq_free(&hq[i][j]);
                bq_free(&cq[i][j]);
            }
        }
    }

    fputs("]}", fp);
}

int main(void) {
    SlabSpec default_slab, readme_slab, readme_wall_slab, pocket_slab, slack_slab;
    slab_init_default(&default_slab);

    slab_init_default(&readme_slab);
    bq_set_i64(&readme_slab.params[P_RISE], 153, 1000);
    bq_set_i64(&readme_slab.params[P_DEAD], 27, 1);
    bq_set_i64(&readme_slab.params[P_LIVE], 2, 1);
    bq_set_i64(&readme_slab.params[P_TIE], 900000, 1);
    bq_set_i64(&readme_slab.params[P_COLUMN], 100000, 1);

    slab_init_default(&readme_wall_slab);
    bq_set_i64(&readme_wall_slab.params[P_RISE], 153, 1000);
    bq_set_i64(&readme_wall_slab.params[P_DEAD], 27, 1);
    bq_set_i64(&readme_wall_slab.params[P_LIVE], 0, 1);
    bq_set_i64(&readme_wall_slab.params[P_TIE], 900000, 1);
    bq_set_i64(&readme_wall_slab.params[P_COLUMN], 100000, 1);

    slab_init_default(&pocket_slab);
    bq_set_i64(&pocket_slab.params[P_SPAN], 9, 1);
    bq_set_i64(&pocket_slab.params[P_RISE], 80, 1000);
    bq_set_i64(&pocket_slab.params[P_DEAD], 677, 20);
    bq_set_i64(&pocket_slab.params[P_LIVE], 45, 1);
    bq_set_i64(&pocket_slab.params[P_BENDING], 25000, 1);
    bq_set_i64(&pocket_slab.params[P_AXIAL], 6000000, 1);
    bq_set_i64(&pocket_slab.params[P_TIE], 900000, 1);
    bq_set_i64(&pocket_slab.params[P_COLUMN], 100000, 1);
    bq_set_i64(&pocket_slab.params[P_PRESTRESS], 4000, 1);

    slab_init_default(&slack_slab);
    bq_set_i64(&slack_slab.params[P_PRESTRESS], 1, 1);

    /* Root keys sorted: boundary_traps, boxes, inertia_convention, schema, sylvester_congruence_null */
    fputs("{\"boundary_traps\":[", stdout);
    print_boundary_trap_json(stdout, "T1_false_safe_f160", 160, 1000, 94540658352371LL, 3125000000000LL);
    fputc(',', stdout);
    print_boundary_trap_json(stdout, "T2_false_unstable_f155", 155, 1000, 13876383689149783LL, 500000000000000LL);
    fputc(',', stdout);
    print_boundary_trap_json(stdout, "T3_false_safe_f153", 153, 1000, 13396864865328993LL, 500000000000000LL);
    fputs("],\"boxes\":[", stdout);

    int p4[4] = {1, 0, 1, 0};
    int p3[3] = {1, 0, 1};
    int p2[2] = {1, 0};
    int p2u[2] = {1, 1};
    int p1[1] = {1};

    CertResult cert;
    SlabBox sb;
    BigRat wall;
    bq_init(&wall);

    /* S1: default 4-bay (dead, live) */
    sbox_init(&sb, &default_slab, 2);
    sb.var_ids[0] = P_DEAD;
    bq_set_i64(&sb.bounds[0].lo, 8, 1);
    bq_set_i64(&sb.bounds[0].hi, 10, 1);
    sb.var_ids[1] = P_LIVE;
    bq_set_i64(&sb.bounds[1].lo, 40, 1);
    bq_set_i64(&sb.bounds[1].hi, 50, 1);
    certify_slab_box_c(&cert, "S1_default_4bay_dead_live", &sb, 4, p4, false, NULL, 10, 512);
    print_cert_json(stdout, &cert);
    cert_free(&cert);
    sbox_free(&sb);

    /* S2: default 4-bay (live, rise) - PARAM_ORDER puts live before rise */
    fputc(',', stdout);
    sbox_init(&sb, &default_slab, 2);
    sb.var_ids[0] = P_LIVE;
    bq_set_i64(&sb.bounds[0].lo, 40, 1);
    bq_set_i64(&sb.bounds[0].hi, 50, 1);
    sb.var_ids[1] = P_RISE;
    bq_set_i64(&sb.bounds[1].lo, 270, 1000);
    bq_set_i64(&sb.bounds[1].hi, 300, 1000);
    certify_slab_box_c(&cert, "S2_default_4bay_rise_live", &sb, 4, p4, false, NULL, 10, 512);
    print_cert_json(stdout, &cert);
    cert_free(&cert);
    sbox_free(&sb);

    /* S3: default 3-bay (rise, bending) */
    fputc(',', stdout);
    sbox_init(&sb, &default_slab, 2);
    sb.var_ids[0] = P_RISE;
    bq_set_i64(&sb.bounds[0].lo, 270, 1000);
    bq_set_i64(&sb.bounds[0].hi, 300, 1000);
    sb.var_ids[1] = P_BENDING;
    bq_set_i64(&sb.bounds[1].lo, 2300, 1);
    bq_set_i64(&sb.bounds[1].hi, 2600, 1);
    certify_slab_box_c(&cert, "S3_default_3bay_rise_bending", &sb, 3, p3, false, NULL, 10, 512);
    print_cert_json(stdout, &cert);
    cert_free(&cert);
    sbox_free(&sb);

    /* S4: default 2-bay (dead, live) */
    fputc(',', stdout);
    sbox_init(&sb, &default_slab, 2);
    sb.var_ids[0] = P_DEAD;
    bq_set_i64(&sb.bounds[0].lo, 8, 1);
    bq_set_i64(&sb.bounds[0].hi, 10, 1);
    sb.var_ids[1] = P_LIVE;
    bq_set_i64(&sb.bounds[1].lo, 40, 1);
    bq_set_i64(&sb.bounds[1].hi, 50, 1);
    certify_slab_box_c(&cert, "S4_default_2bay_dead_live", &sb, 2, p2, false, NULL, 10, 512);
    print_cert_json(stdout, &cert);
    cert_free(&cert);
    sbox_free(&sb);

    /* S5: default 1-bay (rise) */
    fputc(',', stdout);
    sbox_init(&sb, &default_slab, 1);
    sb.var_ids[0] = P_RISE;
    bq_set_i64(&sb.bounds[0].lo, 250, 1000);
    bq_set_i64(&sb.bounds[0].hi, 300, 1000);
    certify_slab_box_c(&cert, "S5_default_1bay_rise", &sb, 1, p1, false, NULL, 10, 512);
    print_cert_json(stdout, &cert);
    cert_free(&cert);
    sbox_free(&sb);

    /* S6: readme 4-bay safe rise */
    fputc(',', stdout);
    sbox_init(&sb, &readme_slab, 1);
    sb.var_ids[0] = P_RISE;
    bq_set_i64(&sb.bounds[0].lo, 155, 1000);
    bq_set_i64(&sb.bounds[0].hi, 175, 1000);
    certify_slab_box_c(&cert, "S6_readme_4bay_safe_rise", &sb, 4, p4, false, NULL, 10, 512);
    print_cert_json(stdout, &cert);
    cert_free(&cert);
    sbox_free(&sb);

    /* U1: default 4-bay uniform 2neg */
    fputc(',', stdout);
    sbox_init(&sb, &default_slab, 1);
    sb.var_ids[0] = P_RISE;
    bq_set_i64(&sb.bounds[0].lo, 150, 1000);
    bq_set_i64(&sb.bounds[0].hi, 160, 1000);
    certify_slab_box_c(&cert, "U1_default_4bay_uniform_2neg", &sb, 4, p4, false, NULL, 10, 512);
    print_cert_json(stdout, &cert);
    cert_free(&cert);
    sbox_free(&sb);

    /* U2: default 4-bay uniform 1neg */
    fputc(',', stdout);
    sbox_init(&sb, &default_slab, 1);
    sb.var_ids[0] = P_RISE;
    bq_set_i64(&sb.bounds[0].lo, 175, 1000);
    bq_set_i64(&sb.bounds[0].hi, 190, 1000);
    certify_slab_box_c(&cert, "U2_default_4bay_uniform_1neg", &sb, 4, p4, false, NULL, 10, 512);
    print_cert_json(stdout, &cert);
    cert_free(&cert);
    sbox_free(&sb);

    /* B1: readme 4-bay straddle */
    fputc(',', stdout);
    sbox_init(&sb, &readme_slab, 1);
    sb.var_ids[0] = P_RISE;
    bq_set_i64(&sb.bounds[0].lo, 150, 1000);
    bq_set_i64(&sb.bounds[0].hi, 160, 1000);
    certify_slab_box_c(&cert, "B1_readme_4bay_straddle", &sb, 4, p4, false, NULL, 10, 512);
    print_cert_json(stdout, &cert);
    cert_free(&cert);
    sbox_free(&sb);

    /* B2: readme 2-bay exact wall */
    fputc(',', stdout);
    sbox_init(&sb, &readme_wall_slab, 1);
    sb.var_ids[0] = P_DEAD;
    bq_set_i64(&sb.bounds[0].lo, 30, 1);
    bq_set_i64(&sb.bounds[0].hi, 32, 1);
    bq_set_i64(&wall, 768007722962LL, 24886693125LL);
    certify_slab_box_c(&cert, "B2_readme_2bay_exact_wall", &sb, 2, p2u, true, &wall, 14, 512);
    print_cert_json(stdout, &cert);
    cert_free(&cert);
    sbox_free(&sb);

    /* C1: narrow 17-grid-defeating interior buckling pocket */
    fputc(',', stdout);
    sbox_init(&sb, &pocket_slab, 1);
    sb.var_ids[0] = P_RISE;
    bq_set_i64(&sb.bounds[0].lo, 40, 1000);
    bq_set_i64(&sb.bounds[0].hi, 120, 1000);
    certify_slab_box_c(&cert, "C1_interior_pocket_17grid_trap", &sb, 4, p4, false, NULL, 10, 512);
    print_cert_json(stdout, &cert);
    cert_free(&cert);
    sbox_free(&sb);

    /* C2: honest UNRESOLVED at max_depth=0 */
    fputc(',', stdout);
    sbox_init(&sb, &readme_slab, 1);
    sb.var_ids[0] = P_RISE;
    bq_set_i64(&sb.bounds[0].lo, 150, 1000);
    bq_set_i64(&sb.bounds[0].hi, 160, 1000);
    certify_slab_box_c(&cert, "C2_honest_unresolved_depth0", &sb, 4, p4, false, NULL, 0, 512);
    print_cert_json(stdout, &cert);
    cert_free(&cert);
    sbox_free(&sb);

    /* D1: domain violation slack tie */
    fputc(',', stdout);
    sbox_init(&sb, &slack_slab, 1);
    sb.var_ids[0] = P_LIVE;
    bq_set_i64(&sb.bounds[0].lo, 40, 1);
    bq_set_i64(&sb.bounds[0].hi, 50, 1);
    certify_slab_box_c(&cert, "D1_domain_violation_slack_tie", &sb, 4, p4, false, NULL, 10, 512);
    print_cert_json(stdout, &cert);
    cert_free(&cert);
    sbox_free(&sb);

    fputs("],\"inertia_convention\":[\"n_pos\",\"n_zero\",\"n_neg\"],\"schema\":\"schur_box_checkerboard_inertia.v1\",\"sylvester_congruence_null\":", stdout);
    print_sylvester_null_json(stdout, 24, 20261214ULL);
    fputs("}\n", stdout);

    bq_free(&wall);
    slab_free(&default_slab);
    slab_free(&readme_slab);
    slab_free(&readme_wall_slab);
    slab_free(&pocket_slab);
    slab_free(&slack_slab);
    return 0;
}
