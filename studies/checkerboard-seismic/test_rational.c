/* Run once without arguments, then separately for each expected rejection. */
#include "rational.h"

static int same(Q a, Q b)
{
    return a.n == b.n && a.d == b.d && cmp(a, b) == 0;
}

int main(int argc, char **argv)
{
    const I half = (I)1 << 126;
    const I high = half + (half - 1), low = -high - 1;
    if (argc == 2) {
        char *end;
        long probe = strtol(argv[1], &end, 10);
        if (*end)
            return 1;
        switch (probe) {
        case 1:  (void)checked_add(high, 1); break;
        case 2:  (void)checked_sub(low, 1); break;
        case 3:  (void)checked_neg(low); break;
        case 4:  (void)checked_mul(low, -1); break;
        case 5:  (void)q(1, 0); break;
        case 6:  (void)q(1, -1); break;
        case 7:  (void)divide(i(0), i(0)); break;
        case 8:  (void)divide(i(low), i(-1)); break;
        case 9:  (void)divide(i(1), i(low)); break;
        case 10: (void)add(q(high, 2), q(high, 3)); break;
        case 11: (void)mul(q(1, high), q(1, high)); break;
        case 12: (void)sq(i(low)); break;
        }
        return 1;  /* Reaching here means no rejection occurred. */
    }

    if (argc != 1 || !same(q(low, 2), i(-half)) ||
        !same(divide(q(low, 3), q(low, 5)), q(5, 3)) ||
        !same(divide(i(2), i(low)), q(-1, half)) ||
        !same(mul(q(high, 2), q(2, high)), i(1)) ||
        !same(sub(i(low), i(low)), i(0)) ||
        !same(add(q(1, high), q(high - 1, high)), i(1)) ||
        cmp(q(high, high - 1), q(high - 1, high - 2)) != -1 ||
        cmp(q(-high, high - 1), q(1 - high, high - 2)) != 1)
        return 1;

    /* The bounded reference products below fit even in a 16-bit int. */
    for (int n = -8; n <= 8; ++n)
        for (int d = 1; d <= 8; ++d)
            for (int m = -8; m <= 8; ++m)
                for (int e = 1; e <= 8; ++e) {
                    Q a = q(n, d), b = q(m, e);
                    if (cmp(a, b) != (n*e > m*d) - (n*e < m*d) ||
                        !same(neg(a), q(-n, d)) ||
                        !same(add(a, b), q(n*e + m*d, d*e)) ||
                        !same(sub(a, b), q(n*e - m*d, d*e)) ||
                        !same(mul(a, b), q(n*m, d*e)) ||
                        (m && !same(divide(a, b), q(m < 0 ? -n*e : n*e, d*abs(m)))))
                        return 1;
                }
    return 0;
}
