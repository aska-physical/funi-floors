"""Reproducible fabrication sweep with an exhaustive whole-mm reference."""

from functools import lru_cache
from itertools import product
from math import isqrt
from random import Random
from time import perf_counter

import stock
from fabrication import BOM, Spec, Tolerance, detect, order


def _orders():
    rng = Random(20261212)
    for i in range(500):
        # Include near-fit pairs of ties and near-fit dozens of stirrup blanks.
        span = rng.randint(5400, 8650)
        shell = rng.randint(46, 78)
        kerf = rng.randint(3, 4)
        if i % 5 == 0:
            span = 6002 - kerf
        elif i % 5 == 1:
            span = rng.randint(8000, 8650)
            shell = 57 - kerf
        spec = Spec(span, shell, rng.randint(90, 145), kerf, rng.randint(11000, 15000))
        yield spec, Tolerance(rng.randint(2, 5), rng.randint(3, 6), rng.randint(1, 4), 1)


@lru_cache(maxsize=4096)
def _packs(length, count, kerf):
    """Independent uniform-cut optimum by enumeration of purchased bar counts."""
    short = (6000 + kerf) // (length + kerf)
    long = (12000 + kerf) // (length + kerf)
    if not short:
        return 0, count
    candidates = []
    for n in range((count + long - 1) // long + 1):
        m = max(0, (count - n * long + short - 1) // short)
        candidates.append((6 * m + 11 * n, m + 2 * n, m + n, (m, n)))
    return min(candidates)[-1]


def _grid(spec, tol):
    """Recompute all purchases using integer arithmetic and no production solvers."""
    def axis(x, r):
        return range(x - r, x + r + 1)

    grid = {}
    for span, shell in product(axis(spec.span, tol.span), axis(spec.shell, tol.shell)):
        q5 = 6 * (1590 + 24 * shell) + 8 * spec.live
        den = 5_000_000 * 8 * 285 * 400
        need = (q5 * 3000 * span**2 + den - 1) // den
        diameter, area = next((mm, a) for mm, a in ((22, 380), (25, 490), (32, 804))
                              if 12 * a >= need)
        ties = (need + area - 1) // area
        d = 280 + shell
        b = d + 500
        # Clear denominators in 100 * v_u / phi for the square column.
        j = 4 * b**2 + d**2
        shear = 250 * q5 * (span**2 - b**2) * j
        moment = 336 * spec.live * span * (span - 500)**2 * b
        num = 400 * (shear + moment)
        den = 15_000_000_000 * d * b * j
        unreinforced = num**2 * (250 + d) <= (33 * den)**2 * 25000
        for spacing in axis(spec.spacing, tol.spacing):
            rails = 0
            if not unreinforced:
                # Solve directly for groups of four. Flooring the subtracted
                # radical before integer ceiling leaves the ceiling unchanged.
                credit = isqrt((17 * den * b * spacing)**2 * 25000 // (250 + d))
                unit = den * 100 * 2 * 78 * 400
                rails = 4 * ((num * b * spacing - credit + unit - 1) // unit)
            for kerf in axis(spec.kerf, tol.kerf):
                x, y = _packs(span, ties, kerf)
                u, v = _packs(2 * d + 330, rails, kerf)
                cost = area * (6 * x + 11 * y) + 600 * u + 1100 * v
                grid[span, shell, spacing, kerf] = BOM(
                    diameter, ties, rails, (x, y), (u, v), cost)
    return grid


def _held(spec, tol, grid, solver):
    decision = detect(spec, tol, solver)
    if decision.status == "CERTIFIED_INVARIANT":
        if decision.witness is not None or decision.bom != next(iter(grid.values())):
            raise RuntimeError(f"invalid released order for {spec} {tol}")
        return False
    if decision.status != "HOLD_AMBIGUOUS" or decision.bom is not None:
        raise RuntimeError(f"invalid decision for {spec} {tol}")
    a, b = decision.witness
    pair = [(s.span, s.shell, s.spacing, s.kerf) for s in (a, b)]
    if (a.live != spec.live or b.live != spec.live or any(p not in grid for p in pair)
            or sum(abs(x - y) for x, y in zip(*pair)) != 1
            or grid[pair[0]] == grid[pair[1]]
            or [order(s, solver) for s in (a, b)] != [grid[p] for p in pair]):
        raise RuntimeError(f"invalid adjacent witness for {spec} {tol}")
    return True


def _partition_cost(pieces, kerf, used=()):
    """Try each partition of seven labeled cuts into feasible bars."""
    if not pieces:
        return sum(600 if x <= 6000 else 1100 for x in used)
    first, *rest = pieces
    best = _partition_cost(rest, kerf, used + (first,))
    for i, x in enumerate(used):
        length = x + kerf + first
        if length <= 12000:
            updated = used[:i] + (length,) + used[i + 1:]
            best = min(best, _partition_cost(rest, kerf, updated))
    return best


def _timed(solver, jobs):
    start = perf_counter()
    plans = [solver(*job) for job in jobs]
    return plans, round(len(jobs) / (perf_counter() - start))


def _verify_plan(plan, pieces, kerf):
    if sorted(x for _, cuts in plan.bars for x in cuts) != sorted(pieces):
        raise RuntimeError("mixed plan omits or adds cuts")
    for length, cuts in plan.bars:
        if length not in (6000, 12000) or not cuts or sum(cuts) + kerf * (len(cuts) - 1) > length:
            raise RuntimeError("infeasible mixed bar")
    short, long = plan.counts
    if plan.cost != 600 * short + 1100 * long or plan.cost != _partition_cost(pieces, kerf):
        raise RuntimeError("incorrect mixed stock cost")


def run(native):
    """Check each complete box and repeat with only nominal-geometry kerf uncertainty."""
    jobs = []
    points = released = invariants = false_releases = 0
    kerf_jumps = detected = tie_changes = rail_changes = 0
    for spec, tol in _orders():
        grid = _grid(spec, tol)
        points += len(grid)
        nominal = (spec.span, spec.shell, spec.spacing, spec.kerf)
        if not order(spec) == grid[nominal] == order(spec, native.optimize):
            raise RuntimeError(f"nominal order disagreement for {spec}")
        invariant = len(set(grid.values())) == 1
        invariants += invariant
        tie_changes += len({(b.tie_mm, b.ties) for b in grid.values()}) > 1
        rail_changes += len({b.rails for b in grid.values()}) > 1
        if not _held(spec, tol, grid, native.optimize):
            released += invariant
            false_releases += not invariant
        subset = {p: b for p, b in grid.items() if p[:3] == nominal[:3]}
        kerf_jumps += len({(b.tie_stock, b.rail_stock) for b in subset.values()}) > 1
        detected += _held(spec, Tolerance(kerf=tol.kerf), subset, native.optimize)
        # Separate same-grade reinforcement kit for each cassette, 40 mm
        # end allowances, two bars each way and three link blanks.
        cuts = (spec.span - 80,) * 2 + (2920,) * 2 + (890 + 2 * spec.shell,) * 3
        jobs.append((cuts, spec.kerf))

    py, py_rate = _timed(stock.optimize, jobs)
    c, c_rate = _timed(native.optimize, jobs)
    if py != c:
        raise RuntimeError("mixed stock plan disagreement")
    for plan, job in zip(c, jobs):
        _verify_plan(plan, *job)
    if false_releases or not (0 < released == invariants < len(jobs)
                              and 0 < kerf_jumps == detected and tie_changes and rail_changes):
        raise RuntimeError("incomplete fabrication sweep")
    return dict(orders=len(jobs), grid_points=points, invariant_orders=invariants,
                invariant_released=released, false_releases=false_releases,
                tie_changes=tie_changes, rail_changes=rail_changes, kerf_jumps=kerf_jumps,
                kerf_jumps_detected=detected, c11_plans_per_second=c_rate,
                python_plans_per_second=py_rate)
