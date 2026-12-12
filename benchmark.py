"""Reproduce both 500-case sweeps. Only deterministic results are pinned."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path
from random import Random
from statistics import median
import sys
from time import perf_counter_ns

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import benchmark_orders
from checkerboard import Case, Slab, certify
from stock import Native
from verify_guards import safe_write_canonical_json, verify_canonical_json_file


def slabs():
    # One explicit parity regression followed by 499 independent parameter draws.
    yield Slab(rise=Q(153, 1000), dead=27, live=2, tie=900_000, column=100_000)
    rng = Random(31819)
    for _ in range(499):
        shell = Q(rng.randint(45, 80), 1000)
        span = Q(rng.randint(70, 100), 10)
        rise = Q(rng.randint(140, 300), 1000)
        # As in verify.solve_funicular_cassette, four 65 mm webs per 3 m strip.
        modulus, webs, rib = 33_000_000, Q(260, 1000), Q(115, 1000)
        bending = modulus * (3 * shell**3 + webs * rib**3) / 12
        axial = modulus * (3 * shell + webs * (rib - shell))
        dead, live = rng.randint(9, 27), rng.randint(2, 36)
        tie = rng.randint(5, 13) * 100_000
        column = rng.randint(3, 24) * 5000
        prestress = (dead + live) * span**2 / (12 * rise)
        yield Slab(span, rise, shell, dead, live, bending, axial, tie, column, prestress)


# Independent displacement formulation. Integrate the shape and its derivatives
# with four Gauss points and retain all interior translations in the eigensolve.
_nodes, _weights = np.polynomial.legendre.leggauss(4)
_t, _w = (_nodes + 1) / 2, _weights / 2
_shape = 3.2 * (_t - 2 * _t**3 + _t**4)
_slope = 3.2 * (1 - 6 * _t**2 + 4 * _t**3)
_curvature = 38.4 * (_t**2 - _t)


def reference(s: Slab, case: Case):
    L, f = float(s.span), float(s.rise)
    n = len(case.pattern)
    load = float(s.dead) + np.array(case.pattern) * float(s.live)
    a = _w @ (_slope * (4 - 8 * _t)) * f / L
    kb = _w @ _curvature**2 * float(s.bending) / L**3
    g = _w @ _slope**2 / L
    # Relative extension of each arch is B x - a v.
    B = np.diff(np.eye(n + 1)[:, 1:-1], axis=0)
    strain = np.hstack((-a * np.eye(n), B))
    K = (float(s.axial) / L) * strain.T @ strain
    K[:n, :n] += kb * np.eye(n)
    K[n:, n:] += (float(s.tie) / L) * B.T @ B + float(s.column) * np.eye(n - 1)
    force = np.r_[(_w @ _shape) * L * load, np.zeros(n - 1)]
    u = np.linalg.solve(K, force)
    H = -(float(s.axial) / L) * strain @ u
    if not np.allclose(H, np.array(case.thrust, float), rtol=1e-10, atol=1e-10):
        raise RuntimeError(f"thrust mismatch for {s} {case.pattern}")

    K[:n, :n] -= np.diag(g * H)
    eigenvalues = np.linalg.eigvalsh(K)
    if not np.isfinite(eigenvalues).all() or min(abs(eigenvalues)) <= 1e-10 * max(abs(eigenvalues)):
        raise RuntimeError("floating reference cannot resolve pivot signs")
    # The eliminated support block contributes n-1 positive eigenvalues.
    negative = int(np.count_nonzero(eigenvalues < 0))
    eccentricity = load * L**2 / (8 * H) - f
    margin = float(s.shell) / 6 - max(abs(eccentricity))
    if abs(margin) <= 1e-12:
        raise RuntimeError("floating reference cannot resolve kern boundary")
    return (n - negative, 0, negative), margin > 0


def replay(s: Slab, case: Case):
    """Check exact witnesses using beam statics and direct quadratic forms."""
    for e in case.escapes:
        x = e.station * s.span
        h = case.thrust[e.bay]
        w = s.dead + s.live * case.pattern[e.bay]
        moment = w * x * (s.span - x) / 2 - h * 4 * s.rise * x * (s.span - x) / s.span**2
        if e.moment != moment or e.eccentricity != moment / h or 6 * abs(moment) <= s.shell * h:
            raise RuntimeError("invalid kern witness")
    v = case.modes.witness
    if case.modes.inertia[2]:
        if v is None or len(v) != len(case.pattern) or sum(
            x * y * k for x, row in zip(v, case.tangent) for y, k in zip(v, row)
        ) >= 0:
            raise RuntimeError("invalid instability witness")


def sweep():
    latencies = []
    singles = caught = false_safe = agreed = cases = 0
    escaped = unstable = both = odd_only = even_only = 0
    patterns = ((1,), (1, 0), (0, 1), (1, 0, 1), (0, 1, 0), (1, 0, 1, 0), (0, 1, 0, 1))
    for s in slabs():
        start = perf_counter_ns()
        result = certify(s)
        latencies.append(perf_counter_ns() - start)
        checks = (result.single,) + result.alternating
        if tuple(c.pattern for c in checks) != patterns:
            raise RuntimeError("incomplete checkerboard coverage")
        singles += result.single.safe
        caught += result.single.safe and not result.safe
        kern = any(c.escapes for c in result.alternating)
        mode = any(c.modes.inertia[2] for c in result.alternating)
        escaped += kern
        unstable += mode
        both += kern and mode
        odd_only += result.failed_spans == (3,)
        even_only += bool(result.failed_spans) and 3 not in result.failed_spans
        oracle_safe = True
        for c in checks:
            signs, inside = reference(s, c)
            replay(s, c)
            cases += 1
            agreed += signs == c.modes.inertia
            oracle_safe &= inside and signs[2] == 0
            if inside != (not c.escapes) or signs != c.modes.inertia:
                raise RuntimeError(f"reference mismatch for {s} {c.pattern}")
        false_safe += result.safe and not oracle_safe

    if not (singles == len(latencies) == 500 and 0 < caught < singles and odd_only and even_only
            and unstable > both and escaped > both and not false_safe):
        raise RuntimeError("incomplete or inconsistent slab sweep")
    return dict(slabs=singles, single_safe=singles, missed_by_single=caught, false_safe=false_safe,
                inertia_agreements=agreed, matrices=cases, kern_escape=escaped, negative_mode=unstable,
                both=both, odd_only=odd_only, even_only=even_only,
                median_us=round(median(latencies) / 1000, 1),
                p95_us=round(sorted(latencies)[474] / 1000, 1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, help="shared library compiled from stock.c")
    parser.add_argument("--write", action="store_true", help="refresh deterministic results")
    args = parser.parse_args()
    slab = sweep()
    shop = benchmark_orders.run(Native(args.library))
    timing = {key: source.pop(key) for source in (slab, shop) for key in list(source)
              if key.endswith(("_us", "_per_second"))}
    results = {"checkerboard": slab, "fabrication": shop}
    target = ROOT / "results" / "sweeps.json"
    if args.write:
        safe_write_canonical_json(target, results)
    verify_canonical_json_file(target, results)
    print(json.dumps(dict(results, timing=timing), indent=2))


if __name__ == "__main__":
    main()
