#ifndef FUNI_RATIONAL_H
#define FUNI_RATIONAL_H

#include <stdio.h>
#include <stdlib.h>

typedef __int128 I;
typedef unsigned __int128 Magnitude;
typedef struct { I n, d; } Q;

static inline void need(int valid)
{
    if (!valid) {
        fputs("REJECT\n", stderr);
        exit(2);
    }
}

static inline I checked_mul(I x, I y)
{
    I z;
    need(!__builtin_mul_overflow(x, y, &z));
    return z;
}

static inline I checked_add(I x, I y)
{
    I z;
    need(!__builtin_add_overflow(x, y, &z));
    return z;
}

static inline I checked_sub(I x, I y)
{
    I z;
    need(!__builtin_sub_overflow(x, y, &z));
    return z;
}

static inline I checked_neg(I x)
{
    return checked_sub(0, x);
}

/* The magnitude of the signed minimum fits only in the unsigned type. */
static inline Magnitude magnitude(I x)
{
    return x < 0 ? (Magnitude)(-(x + 1)) + 1 : (Magnitude)x;
}

static inline Magnitude gcd_mag(Magnitude x, Magnitude y)
{
    while (y) {
        Magnitude remainder = x % y;
        x = y;
        y = remainder;
    }
    return x;
}

/* All Q values have positive denominators and are in lowest terms. */
static inline Q q(I n, I d)
{
    need(d > 0);
    I g = (I)gcd_mag(magnitude(n), d);  /* 1 <= g <= d */
    return (Q){n / g, d / g};
}

static inline Q i(I n)
{
    return (Q){n, 1};
}

static inline Q neg(Q a)
{
    return (Q){checked_neg(a.n), a.d};
}

static inline Q combine(Q a, Q b, int subtract)
{
    I g = (I)gcd_mag(a.d, b.d);
    I x = checked_mul(a.n, b.d / g);
    I y = checked_mul(b.n, a.d / g);
    I n = subtract ? checked_sub(x, y) : checked_add(x, y);
    /* Only factors in g can still cancel. Cancel before the final product. */
    I h = (I)gcd_mag(magnitude(n), g);
    return (Q){n / h, checked_mul(a.d / g, b.d / h)};
}

static inline Q add(Q a, Q b)
{
    return combine(a, b, 0);
}

static inline Q sub(Q a, Q b)
{
    return combine(a, b, 1);
}

static inline Q mul(Q a, Q b)
{
    I g = (I)gcd_mag(magnitude(a.n), b.d);
    I h = (I)gcd_mag(magnitude(b.n), a.d);
    return (Q){checked_mul(a.n / g, b.n / h), checked_mul(a.d / h, b.d / g)};
}

static inline Q sq(Q a)
{
    return mul(a, a);
}

static inline Q divide(Q a, Q b)
{
    need(b.n != 0);
    if (!a.n)
        return i(0);
    Magnitude common = gcd_mag(magnitude(a.n), magnitude(b.n));
    I h = (I)gcd_mag(a.d, b.d);
    if (common == ((Magnitude)1 << 127)) {
        /* Both nonzero numerators equal the signed minimum. */
        return (Q){b.d / h, a.d / h};
    }
    I x = a.n / (I)common;
    I y = b.n / (I)common;
    if (y < 0) {
        x = checked_neg(x);
        y = checked_neg(y);
    }
    return (Q){checked_mul(x, b.d / h), checked_mul(a.d / h, y)};
}

/* Compare by continued fractions. Reciprocating reverses the order at
   each step and avoids cross products even at the representation limits. */
static inline int cmp(Q a, Q b)
{
    if ((a.n < 0) != (b.n < 0))
        return a.n < 0 ? -1 : 1;
    int sign = a.n < 0 ? -1 : 1;
    Magnitude x = magnitude(a.n), y = magnitude(b.n), d = a.d, e = b.d;
    for (;;) {
        Magnitude u = x / d, v = y / e;
        if (u != v)
            return u < v ? -sign : sign;
        Magnitude r = x % d, s = y % e;
        if (!r || !s)
            return r == s ? 0 : (!r ? -sign : sign);
        x = d;
        d = r;
        y = e;
        e = s;
        sign = -sign;
    }
}

#endif
