"""Independent beam reactions, corner enumeration and exact false-pass controls."""

from fractions import Fraction as Q
from itertools import product

import algebra
import modes
from vault import Box, Point, envelope, failure_mask, heights, peak, seat


TRAP = Box(Point(9030, Q("317.45"), Q("61.22"), Q(".11199"), 2, Q(".24"), 29),
           Point(9050, Q("317.55"), Q("61.24"), Q(".11201"), 14, Q(".26"), 31))
WITNESS = TRAP.midpoint()._replace(spread=Q(10))
STATION = Q(5, 24)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def beam(p, r):
    """Form M and V independently by cutting at r L, including the load step."""
    length, f, t, eta, delta, _, _ = p
    b, w = seat(delta), Q(7)
    x = r*length
    left = w*length*(2 + eta)/4
    h = w*length**2/(8*(f - b))
    dx = max(Q(0), x - length/2)
    m = left*x - w*(1 + eta)*x*x/2 + w*eta*dx*dx
    v = left - w*(1 + eta)*x + 2*w*eta*dx
    e = b + m/h - 4*f*r*(1 - r)
    return e, abs(v)/h, h*(1 + 6*abs(e)/t)/(300*t)


def margin_poly(f, b, eta, t):
    a = eta*(f - b)
    return t/6 - b, 2*b - a, a - b


def catalogue_roots(box):
    """The catalogue has positive margins at both ends of each critical half."""
    p = margin_poly(box.high.rise, heights(box)[1], box.high.eta, box.low.thickness)
    require(min(p[0], sum(p)) > 0 and p[2] > 0, "unexpected endpoint or curvature")
    tests = algebra.half_span(p)
    n = tests["sturm"]
    require(n == tests["hermite"] and (n == 0 or tests["schur"]),
            "catalogue crossing counts disagree")
    return n


def station_clearance(grid):
    """At fixed u the heavier half dominates. The b dependence is affine."""
    lo, hi = TRAP.low, TRAP.high
    return min(lo.thickness/6 - b*(1-u)**2 - hi.eta*(hi.rise-b)*u*(1-u)
               for r in grid for u in [2*min(r, 1-r)] for b in heights(TRAP))


def guards():
    for p in (WITNESS._replace(span=True), WITNESS._replace(eta="1/10"),
              WITNESS._replace(spread=21), WITNESS._replace(thickness=0),
              WITNESS._replace(rise=5), WITNESS._replace(eta=Q(1, 7))):
        try:
            Box(p, p)
        except ValueError:
            continue
        raise ArithmeticError("accepted invalid point")
    try:
        Box(TRAP.high, TRAP.low)
    except ValueError:
        pass
    else:
        raise ArithmeticError("accepted reversed intervals")
    for eta, expected in [(0, 5), (Q(1, 35), 5), (Q(1, 10), Q(245, 24))]:
        require(peak(Q(355), Q(5), eta) == expected, "support/vertex transition")
    for d, expected in [((1, 2), (Q(19, 20), Q(9, 5))),
                        ((12, 15), (Q(15, 4), Q(24, 5)))]:
        box = Box(*(WITNESS._replace(spread=k) for k in d))
        require(heights(box) == expected, "off-centre spread interval")
    limits = envelope(TRAP, 600)
    for mask, changes in [(2, {"mu": Q(1, 20)}), (4, {"capacity": 5})]:
        box = Box(TRAP.low._replace(**changes), TRAP.high)
        require(failure_mask(box, limits) == mask | 1, "independent joint gate")
    require(not modes.lost(modes.LOWER, modes.ETA)
            and modes.lost(modes.UPPER, modes.ETA), "fold bracket")


def report():
    algebra.self_check()
    guards()
    lo, hi = TRAP.low, TRAP.high
    worst = envelope(TRAP, 875)
    require(failure_mask(TRAP, worst) == 9, "expected kern escape and first loss")
    require(failure_mask(TRAP, envelope(TRAP, 600)) == 1, "isolate the kern escape")
    middle = Box(TRAP.midpoint(), TRAP.midpoint())
    require(not failure_mask(middle, envelope(middle, 875)), "nominal failure")

    clearances = []
    for corner in product(*zip(lo, hi)):
        p = Point(*corner)
        box = Box(p, p)
        maxima = envelope(box, 875)
        require(not failure_mask(box, maxima), "unexpected failing corner")
        poly = margin_poly(p.rise, seat(p.spread), p.eta, p.thickness)
        require(poly[0] > 0 and algebra.roots(poly, 0, 1) == 0, "corner crossing")
        clearances.append(p.thickness/6 - maxima.eccentricity)
        for j in range(16):
            r = Q(j, 15)
            e, shear, stress = beam(p, r)
            u = 2*min(r, 1-r)
            b = seat(p.spread)
            sign = 1 if 2*r <= 1 else -1
            require(e == b*(1-u)**2 + sign*p.eta*(p.rise-b)*u*(1-u),
                    "eccentricity differs from independent beam cut")
            require(abs(e) <= maxima.eccentricity and shear <= maxima.shear_ratio
                    and stress <= maxima.edge_stress, "beam cut violates bound")
    grids = {"j/15": [Q(i, 15) for i in range(16)],
             "j/16": [Q(i, 16) for i in range(17)],
             "(2j+1)/32": [Q(2*i + 1, 32) for i in range(16)]}
    grid = {name: station_clearance(points) for name, points in grids.items()}
    require(len(clearances) == 128 and min(*clearances, *grid.values()) > 0,
            "expected strict corner and grid clearances")

    p = WITNESS
    require(all(a < x < b for a, x, b in zip(lo, p, hi)), "not strictly interior")
    e, shear, stress = beam(p, STATION)
    require(e == Q(245, 24) and e - p.thickness/6 == Q(1, 300)
            and shear < p.mu and stress < p.capacity, "wrong interior witness")
    point = Box(p, p)
    loads = {}
    for spacing, expected in ((600, 1), (875, 9)):
        limits = envelope(point, spacing)
        require(failure_mask(point, limits) == expected, "wrong interior failure")
        loads[str(spacing)] = str(limits.load)
    fold = modes.first_fold(p.eta/125000)
    left, right = map(Q, fold["P"])
    require(Q(loads["600"]) < left < right < Q(loads["875"]), "witness fold order")
    tangent = 6*e
    tiny = Q(1, 2**49)
    # Binary64 has spacing 2^-47 in [32,64). Round to nearest using integers.
    tests = {}
    for name, t, count in (("escape", p.thickness, 2), ("below", tangent - tiny, 2),
                           ("tangent", tangent, 1), ("above", tangent + tiny, 0)):
        poly = margin_poly(p.rise, seat(p.spread), p.eta, t)
        result = algebra.half_span(poly)
        require(result == {"sturm": count, "hermite": count, "schur": True},
                "root certificates disagree")
        if name != "escape":
            require(round(t*2**47) == tangent*2**47, "different binary64 input")
        tests[name] = {"t": str(t), **result}
    return {"corner_pass": len(clearances), "corner_clearance_mm": str(min(clearances)),
            "grid_clearances_mm": {k: str(v) for k, v in grid.items()},
            "witness_load_by_spacing": loads, "witness_fold": fold,
            "point": list(map(str, p)), "x/L": str(STATION), "e_mm": str(e),
            "kern_excess_mm": str(e - p.thickness/6), "root_tests": tests,
            "box_extrema": dict(zip(worst._fields, map(str, worst)))}
