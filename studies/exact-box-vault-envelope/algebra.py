"""Exact root tests for polynomials in ascending powers."""

from fractions import Fraction as Q
from math import comb


def _exact(x):
    if type(x) not in (int, Q):
        raise ValueError("expected an integer or Fraction")
    return Q(x)


def _trim(p):
    while p and not p[-1]:
        p.pop()
    return p


def _poly(coeffs):
    p = _trim([_exact(x) for x in coeffs])
    if not p:
        raise ValueError("zero polynomial")
    return p


def _variations(chain, x):
    signs = []
    for p in chain:
        value = 0
        for c in reversed(p):
            value = value * x + c
        if value:
            signs.append(value > 0)
        elif p is chain[0]:
            raise ValueError("root at endpoint")
    return sum(a != b for a, b in zip(signs, signs[1:]))


def roots(coeffs, lo, hi):
    """Count distinct real roots by Sturm on (lo, hi). Reject endpoint roots."""
    lo, hi = _exact(lo), _exact(hi)
    if lo >= hi:
        raise ValueError("empty interval")
    p = _poly(coeffs)
    chain = [p]
    d = [i * p[i] for i in range(1, len(p))]
    while d:
        chain.append(d)
        r = p.copy()
        while len(r) >= len(d):
            k, c = len(r) - len(d), r[-1] / d[-1]
            for j, b in enumerate(d):
                r[k + j] -= c * b
            _trim(r)
        p, d = d, [-c for c in r]
    return _variations(chain, lo) - _variations(chain, hi)


def hermite(coeffs):
    """Count distinct real roots on the whole line by Hermite signature."""
    p = _poly(coeffs)
    n = len(p) - 1
    a = [x / p[-1] for x in reversed(p)]
    # Newton sums s[k] include multiplicities. H[i,j] = s[i+j].
    s = [Q(n)]
    for k in range(1, 2 * n - 1):
        lower = sum(a[j] * s[k - j] for j in range(1, min(k, n + 1)))
        s.append(-lower - (k * a[k] if k <= n else 0))
    h = [s[i:i + n] for i in range(n)]
    signature = 0
    for i in range(n):
        if not h[i][i]:
            # If row i survives, e_i ± e_j gives a nonzero pivot.
            j = next((j for j in range(i + 1, n) if h[i][j]), None)
            if j is None:
                continue
            sign = 1 if h[i][j] * h[j][j] >= 0 else -1
            h[i][i] = 2 * sign * h[i][j] + h[j][j]
            for k in range(i + 1, n):
                h[i][k] = h[k][i] = h[i][k] + sign * h[j][k]
        pivot = h[i][i]
        signature += 1 if pivot > 0 else -1
        for j in range(i + 1, n):
            for k in range(j, n):
                h[j][k] = h[k][j] = h[j][k] - h[i][j] * h[i][k] / pivot
    return signature


def schur(coeffs):
    """Strict Schur–Cohn test for all roots in the open unit disk."""
    p = _poly(coeffs)
    while len(p) > 1:
        r = p[0] / p[-1]
        if abs(r) >= 1:
            return False
        # (p(z) - r z^n p(1/z)) / z
        p = [x - r * y for x, y in zip(p[1:], reversed(p[:-1]))]
    return True


def half_span(coeffs):
    """Test p(u) on (0,1). The disk test uses p((z+1)/2)."""
    p = _poly(coeffs)
    q = [sum(p[i] * comb(i, j) / 2**i for i in range(j, len(p)))
         for j in range(len(p))]
    return {"sturm": roots(p, 0, 1), "hermite": hermite(p), "schur": schur(q)}


def self_check():
    for p, local, real, disk in (
        ((3, -16, 16), 2, 2, True),   # two crossings
        ((1, -4, 4), 1, 1, True),     # tangency
        ((5, -16, 16), 0, 0, True),   # complex pair inside the disk
        ((2, -5, 2), 1, 2, False),    # roots at 1/2 and 2
        ((-1, 0, 0, 8), 1, 1, False),  # Hermite zero diagonal with coupling
    ):
        if half_span(p) != {"sturm": local, "hermite": real, "schur": disk}:
            raise ArithmeticError(f"root count for {p}")
    if schur((1, 0, 1)) or schur((0, 1, 1)):
        raise ArithmeticError("accepted a unit circle root")
    for p in ((0,), (0, 1), (1, -1)):
        try:
            roots(p, 0, 1)
        except ValueError:
            continue
        raise ArithmeticError(f"accepted degenerate input {p}")
