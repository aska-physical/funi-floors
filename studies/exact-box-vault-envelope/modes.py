"""Exact isolation and branch counts for the two-coordinate rib in MODES.md."""

from fractions import Fraction as Q
from math import isqrt

from algebra import hermite, roots


A, B = Q(3, 4), Q(9, 16)
D, OFFSET = A - B, 1 - A
ETA = Q(1, 10**6)
NOMINAL = Q(8, 10**7)
LOWER, UPPER = Q(390555929, 10**9), Q(390555930, 10**9)
NOMINAL_LOWER, NOMINAL_UPPER = Q(390565475, 10**9), Q(390565476, 10**9)
BIF = Q(25, 64)
R = Q(1, 10**20)


def _system(z, eta, pitchfork):
    """Augment stationarity with det Hessian, or desingularise on y = 0."""
    x, y, p = z
    s = x*x + y*y - B
    f = x*(s - D) + p - OFFSET
    c, h, d = s - D + 2*x*x, 2*x*y, s + 2*y*y
    if pitchfork:
        if eta:
            raise ValueError("no invariant symmetry axis")
        return (f, y, d), ((c, h, 1), (0, 1, 0), (2*x, 6*y, 0))
    det_x = 2*x*(3*d + c - 4*y*y)
    det_y = 2*y*(d + 3*c - 4*x*x)
    return (f, y*s - eta, c*d - h*h), ((c, h, 1), (h, d, 0), (det_x, det_y, 0))


def _krawczyk(z, eta, pitchfork=False):
    """Strict containment using the infinity norm enclosure of the Jacobian."""
    f, ((c, h, _), (a, b, _), (u, v, _)) = _system(z, eta, pitchfork)
    if max(map(abs, z[:2])) + R >= 1 or a*v == b*u:
        raise ArithmeticError("invalid Krawczyk centre")
    # Invert J(z) by eliminating P from the last two rows.
    scale = Q(1) / (a*v - b*u)
    dx = (0, v*scale, -b*scale)
    dy = (0, -u*scale, a*scale)
    dp = tuple(int(i == 0) - c*dx[i] - h*dy[i] for i in range(3))
    for row in (dx, dy, dp):
        residual = abs(sum(k*t for k, t in zip(row, f)))
        # ||J(box) - J(z)||_inf <= 144 R. See MODES.md.
        if residual + 144*sum(map(abs, row))*R**2 >= R:
            raise ArithmeticError("inconclusive Krawczyk inclusion")


def _centre(first_loss, eta=ETA):
    """Seed the imperfect fold by bisection in s. Only the inclusion certifies it."""
    lo, hi = (Q(0), Q(1, 10000)) if first_loss else (Q(-1, 3), Q(-5, 16))
    poly = (-2*D*eta**2, 0, 0, 2*B - D, 3)
    if roots(poly, lo, hi) != 1 or hermite(poly) != 2:
        raise ArithmeticError("fold count")
    for _ in range(100):
        s = (lo + hi)/2
        if (s**3*(3*s + 2*B - D) > 2*D*eta**2) == first_loss:
            hi = s
        else:
            lo = s
    n = 10**24
    y = eta/s
    x = Q(isqrt((s + B - y*y)*n*n // 1), n)
    return x, Q(y*n // 1, n), Q((OFFSET + x*(D - s))*n // 1, n)


def _isolate(z, eta, first_loss):
    x, y, p = z
    for sign in (1, -1):
        _krawczyk((sign*x, y, OFFSET + sign*(p - OFFSET)), eta,
                  pitchfork=first_loss and eta == 0)
    if x <= R or (eta and (1 if first_loss else -1)*(x*x + y*y - B) <= 4*R):
        raise ArithmeticError("ambiguous event")
    return {"x": str(x), "y": str(y), "P": [str(p - R), str(p + R)]}


def first_fold(epsilon):
    """Isolate the positive-x fold at the witness imperfection."""
    return _isolate(_centre(True, epsilon), epsilon, True)


def _quintic(p, eta):
    e = eta**2
    return (-D*D*e, 2*D*e, B*D*D - e - (p - OFFSET)**2, D*(D - 2*B), B - 2*D, 1)


def lost(load, epsilon):
    """Has the positive-x minimum reached its first instability?"""
    if (any(type(v) not in (int, Q) for v in (load, epsilon))
            or load < 0 or not 0 <= epsilon <= ETA):
        raise ValueError("expected a nonnegative rational load and model imperfection")
    if not epsilon:
        return load >= BIF
    lower, upper = {NOMINAL: (NOMINAL_LOWER, NOMINAL_UPPER),
                    ETA: (LOWER, UPPER)}.get(epsilon, (LOWER, BIF))
    if lower < load < upper:
        # Two positive-x roots on this interval coalesce at the first loss.
        return roots(_quintic(load, epsilon), 0, D) < 2
    return load >= upper


def _indices(p, cuts=None):
    """Counts by Morse index at regular probes. cuts bracket the two det zeros."""
    load = p - OFFSET
    if cuts is None:
        poly = (load, -A, 0, 1)
        half, edge = Q(1, 2), Q(3, 4)
        bounds = (-2, -edge, -half, half, edge, 2)
    else:
        if not load:
            raise ValueError("s = D needs both signs of x")
        poly = _quintic(p, ETA)
        neg, pos = cuts
        bounds = (-2, neg - 4*R, neg + 4*R, pos - 4*R, pos + 4*R, 2)
    counts = [roots(poly, a, b) for a, b in zip(bounds, bounds[1:])]
    if sum(counts) != hermite(poly):
        raise ArithmeticError("root outside counted intervals")
    a, b, c, d, e = counts
    if cuts is None:
        return a + e, b + d + 2*int(load**2 < B*D*D), c
    if b or d:
        raise ArithmeticError("undecided Morse index")
    return e, c, a


def _kink(p, radius, expected, cuts=None):
    # Nearest rounding with the exact binary64 spacing on [1/4, 1/2).
    step = Q(1, 2**54)
    rounded = round(p/step)*step
    if not OFFSET < rounded < Q(1, 2) or abs(p - rounded) + radius >= step/2:
        raise ArithmeticError("different binary64 loads")
    loads = [p - radius, p + radius]
    pair = [_indices(load, cuts) for load in loads]
    if pair != expected:
        raise ArithmeticError("wrong change in equilibrium count")
    return {"loads": list(map(str, loads)), "rounded": str(rounded),
            "by_index": [list(row) for row in pair]}


def report():
    snap, loss = _centre(False), _centre(True)
    x, y, p = loss
    try:
        _krawczyk((x, y, p + 3*R), ETA)
    except ArithmeticError:
        pass
    else:
        raise ArithmeticError("accepted a displaced fold box")
    perfect = {"symmetric_limit": _isolate((Q(1, 2), Q(0), Q(1, 2)), 0, False),
               "first_loss": _isolate((Q(3, 4), Q(0), BIF), 0, True)}
    imperfect = {"symmetric_limit": _isolate(snap, ETA, False),
                 "first_loss": _isolate(loss, ETA, True)}
    nominal = _centre(True, NOMINAL)
    if not NOMINAL_LOWER < nominal[2] - R < nominal[2] + R < NOMINAL_UPPER:
        raise ArithmeticError("unverified nominal threshold")
    for z, eta in ((loss, ETA), (nominal, NOMINAL), (_centre(True, ETA/2), ETA/2)):
        if lost(z[2] - R, eta) or not lost(z[2] + R, eta):
            raise ArithmeticError("inconsistent first-loss test")
    cuts = tuple(x*x + y*y - B for x, y, _ in (snap, loss))
    if not LOWER < loss[2] - R < loss[2] + R < UPPER < BIF < snap[2] - R:
        raise ArithmeticError("wrong order of critical loads")
    # One probe per regular load interval, in each model.
    probes = (-1, Q(1, 20), Q(1, 5), Q(9, 20), 1)
    expected = [(1, 0, 0), (1, 1, 1), (2, 2, 1), (1, 1, 1), (1, 0, 0)]
    for partition in (None, cuts):
        if [_indices(p, partition) for p in probes] != expected:
            raise ArithmeticError("branch census")

    perfect["binary64"] = _kink(BIF, Q(1, 2**57), expected[2:4])
    imperfect["binary64"] = _kink(loss[2], R, expected[2:4], cuts)
    return {"radius": str(R), "perfect": perfect, "eta": str(ETA),
            "imperfect": imperfect, "nominal_eta": str(NOMINAL),
            "nominal_first_loss": _isolate(nominal, NOMINAL, True)}
