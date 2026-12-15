"""Deterministic zero-float exact-Q replay driver for 5-way Python/C11 SHA-256 parity.

Emits canonical JSON to stdout with zero stderr and zero floating-point operations.
Every rational number is serialized as ``"p"`` (if denominator is 1) or ``"p/q"``.
"""

from __future__ import annotations

from fractions import Fraction as Q
import json
from pathlib import Path
import sys
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
STUDY_DIR = Path(__file__).resolve().parent
for _p in (str(ROOT), str(STUDY_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from checkerboard import Slab, evaluate
from schur_box import (
    SlabBox,
    SlabBoxCertificate,
    apply_congruence,
    certify_slab_box,
    exact_congruence,
    quadratic_form,
    require_cert,
)


def fmt_q(value: Q) -> str:
    """Format an exact Fraction canonically as ``"p"`` or ``"p/q"``."""
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"


def _serialize_certificate(case_id: str, cert: SlabBoxCertificate) -> dict[str, Any]:
    return {
        "id": case_id,
        "pattern": list(cert.pattern),
        "var_names": list(cert.var_names),
        "bounds": [[fmt_q(lo), fmt_q(hi)] for lo, hi in cert.bounds],
        "method": cert.method,
        "status": cert.status,
        "domain_valid": cert.domain_valid,
        "certified_inertia": list(cert.certified_inertia) if cert.certified_inertia is not None else None,
        "wall_inertias": [list(t) for t in cert.wall_inertias] if cert.wall_inertias is not None else None,
        "certified_subboxes": cert.certified_subboxes,
        "unresolved_subboxes": cert.unresolved_subboxes,
        "max_depth_reached": cert.max_depth_reached,
        "root_minor_extrema": [[fmt_q(lo), fmt_q(hi)] for lo, hi in cert.root_minor_extrema],
        "witnesses": [
            {
                "point": [fmt_q(v) for v in w.point],
                "inertia": list(w.inertia),
                "mode_vector": [fmt_q(v) for v in w.mode_vector] if w.mode_vector is not None else None,
                "cleared_rayleigh_form": fmt_q(w.rayleigh_numerator) if w.rayleigh_numerator is not None else None,
            }
            for w in cert.witnesses
        ],
    }


def _lcg_next(state: int) -> tuple[int, int]:
    """Deterministic 64-bit LCG (Knuth MMIX constants) mirrored identically in C11."""
    nxt = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
    val = (nxt >> 33) & 0x7FFFFFFF
    return nxt, val


def _signed_small(state: int, bound: int) -> tuple[int, int]:
    state, raw = _lcg_next(state)
    return state, (raw % (2 * bound + 1)) - bound


def run_sylvester_congruence_null(n_trials: int = 24, seed: int = 20261214) -> dict[str, Any]:
    """Matched random symmetric-matrix null verifying Sylvester's law ``In(P^T H P) == In(H)``.

    Exercises dimensions 2..5 across positive-definite, indefinite, zero-diagonal-pivot,
    and rank-deficient singular symmetric matrices under exact unimodular integer
    congruences ``P = L U`` (``det(P) = 1``).
    """
    state = seed & ((1 << 64) - 1)
    trials: list[dict[str, Any]] = []
    all_invariant = True

    for t in range(n_trials):
        dim = 2 + (t % 4)  # 2, 3, 4, 5
        kind = t % 4  # 0: general indef, 1: SPD (A^T A + I), 2: zero-diagonal pivot, 3: rank-deficient singular

        h_mat = [[Q(0) for _ in range(dim)] for _ in range(dim)]
        if kind == 1:
            # Strictly SPD: A^T A + I
            a_mat = [[0] * dim for _ in range(dim)]
            for i in range(dim):
                for j in range(dim):
                    state, v = _signed_small(state, 3)
                    a_mat[i][j] = v
            for i in range(dim):
                for j in range(i, dim):
                    s = sum(a_mat[k][i] * a_mat[k][j] for k in range(dim)) + (1 if i == j else 0)
                    h_mat[i][j] = h_mat[j][i] = Q(s)
        elif kind == 3:
            # Rank-deficient singular symmetric: sum of (dim - 1) rank-1 outer products
            for r in range(dim - 1):
                vec = []
                for _ in range(dim):
                    state, v = _signed_small(state, 3)
                    vec.append(v)
                sign = 1 if (r % 2 == 0) else -1
                for i in range(dim):
                    for j in range(i, dim):
                        h_mat[i][j] = h_mat[j][i] = h_mat[i][j] + Q(sign * vec[i] * vec[j])
        else:
            for i in range(dim):
                for j in range(i, dim):
                    state, v = _signed_small(state, 5)
                    h_mat[i][j] = h_mat[j][i] = Q(v)
            if kind == 2:
                # Force zero leading diagonal pivot with guaranteed nonzero off-diagonal
                h_mat[0][0] = Q(0)
                if h_mat[0][1] == 0:
                    h_mat[0][1] = h_mat[1][0] = Q(3)

        # Build exact unimodular integer congruence P = L * U with det(P) = 1.
        l_mat = [[1 if i == j else 0 for j in range(dim)] for i in range(dim)]
        u_mat = [[1 if i == j else 0 for j in range(dim)] for i in range(dim)]
        for i in range(dim):
            for j in range(i):
                state, v = _signed_small(state, 2)
                l_mat[i][j] = v
            for j in range(i + 1, dim):
                state, v = _signed_small(state, 2)
                u_mat[i][j] = v
        p_mat = [
            [Q(sum(l_mat[i][k] * u_mat[k][j] for k in range(dim))) for j in range(dim)]
            for i in range(dim)
        ]

        cong_mat = apply_congruence(p_mat, h_mat)
        _, _, modes_h = exact_congruence(h_mat)
        _, _, modes_c = exact_congruence(cong_mat)
        match = modes_h.inertia == modes_c.inertia
        require_cert(match, "SYLVESTER_VIOLATION", f"trial {t}: {modes_h.inertia} != {modes_c.inertia}")
        if not match:
            all_invariant = False
        trials.append(
            {
                "trial": t,
                "dim": dim,
                "kind": ["indefinite", "spd", "zero_pivot", "singular"][kind],
                "inertia_H": list(modes_h.inertia),
                "inertia_PtHP": list(modes_c.inertia),
                "invariant": match,
            }
        )

    return {
        "n_trials": n_trials,
        "seed": seed,
        "all_invariant": all_invariant,
        "trials": trials,
    }


def build_replay_payload() -> dict[str, Any]:
    """Execute the deterministic exact-Q box, boundary-trap, and Sylvester-null catalog."""
    default_slab = Slab()
    readme_slab = Slab(
        rise=Q(153, 1000),
        dead=Q(27),
        live=Q(2),
        tie=Q(900000),
        column=Q(100000),
    )
    readme_wall_slab = Slab(
        rise=Q(153, 1000),
        dead=Q(27),
        live=Q(0),
        tie=Q(900000),
        column=Q(100000),
    )
    pocket_slab = Slab(
        span=Q(9),
        rise=Q(80, 1000),
        shell=Q(120, 1000),
        dead=Q(677, 20),
        live=Q(45),
        bending=Q(25000),
        axial=Q(6000000),
        tie=Q(900000),
        column=Q(100000),
        prestress=Q(4000),
    )
    slack_slab = Slab(prestress=Q(1))

    box_specs: list[tuple[str, SlabBox, tuple[int, ...], dict[str, Any]]] = [
        (
            "S1_default_4bay_dead_live",
            SlabBox(base=default_slab, intervals={"dead": (Q(8), Q(10)), "live": (Q(40), Q(50))}),
            (1, 0, 1, 0),
            {"max_depth": 10},
        ),
        (
            "S2_default_4bay_rise_live",
            SlabBox(
                base=default_slab,
                intervals={"rise": (Q(270, 1000), Q(300, 1000)), "live": (Q(40), Q(50))},
            ),
            (1, 0, 1, 0),
            {"max_depth": 10},
        ),
        (
            "S3_default_3bay_rise_bending",
            SlabBox(
                base=default_slab,
                intervals={"rise": (Q(270, 1000), Q(300, 1000)), "bending": (Q(2300), Q(2600))},
            ),
            (1, 0, 1),
            {"max_depth": 10},
        ),
        (
            "S4_default_2bay_dead_live",
            SlabBox(base=default_slab, intervals={"dead": (Q(8), Q(10)), "live": (Q(40), Q(50))}),
            (1, 0),
            {"max_depth": 10},
        ),
        (
            "S5_default_1bay_rise",
            SlabBox(base=default_slab, intervals={"rise": (Q(250, 1000), Q(300, 1000))}),
            (1,),
            {"max_depth": 10},
        ),
        (
            "S6_readme_4bay_safe_rise",
            SlabBox(base=readme_slab, intervals={"rise": (Q(155, 1000), Q(175, 1000))}),
            (1, 0, 1, 0),
            {"max_depth": 10},
        ),
        (
            "U1_default_4bay_uniform_2neg",
            SlabBox(base=default_slab, intervals={"rise": (Q(150, 1000), Q(160, 1000))}),
            (1, 0, 1, 0),
            {"max_depth": 10},
        ),
        (
            "U2_default_4bay_uniform_1neg",
            SlabBox(base=default_slab, intervals={"rise": (Q(175, 1000), Q(190, 1000))}),
            (1, 0, 1, 0),
            {"max_depth": 10},
        ),
        (
            "B1_readme_4bay_straddle",
            SlabBox(base=readme_slab, intervals={"rise": (Q(150, 1000), Q(160, 1000))}),
            (1, 0, 1, 0),
            {"max_depth": 10},
        ),
        (
            "B2_readme_2bay_exact_wall",
            SlabBox(base=readme_wall_slab, intervals={"dead": (Q(30), Q(32))}),
            (1, 1),
            {"wall": Q(768007722962, 24886693125)},
        ),
        (
            "C1_interior_pocket_17grid_trap",
            SlabBox(base=pocket_slab, intervals={"rise": (Q(40, 1000), Q(120, 1000))}),
            (1, 0, 1, 0),
            {"max_depth": 10},
        ),
        (
            "C2_honest_unresolved_depth0",
            SlabBox(base=readme_slab, intervals={"rise": (Q(150, 1000), Q(160, 1000))}),
            (1, 0, 1, 0),
            {"max_depth": 0},
        ),
        (
            "D1_domain_violation_slack_tie",
            SlabBox(base=slack_slab, intervals={"live": (Q(40), Q(50))}),
            (1, 0, 1, 0),
            {"max_depth": 10},
        ),
    ]

    boxes_out = [
        _serialize_certificate(cid, certify_slab_box(sbox, pat, **kwargs))
        for cid, sbox, pat, kwargs in box_specs
    ]

    # Exact near-singular boundary trap points (float64 sign-flips verified in benchmark.py).
    trap_specs: list[tuple[str, Q, Q, tuple[int, ...]]] = [
        (
            "T1_false_safe_f160",
            Q(160, 1000),
            Q(94540658352371, 3125000000000),
            (1, 0, 1, 0),
        ),
        (
            "T2_false_unstable_f155",
            Q(155, 1000),
            Q(13876383689149783, 500000000000000),
            (1, 0, 1, 0),
        ),
        (
            "T3_false_safe_f153",
            Q(153, 1000),
            Q(13396864865328993, 500000000000000),
            (1, 0, 1, 0),
        ),
    ]
    traps_out: list[dict[str, Any]] = []
    for tid, rise_q, dead_q, pat in trap_specs:
        slab_pt = Slab(rise=rise_q, dead=dead_q, live=Q(2), tie=Q(900000), column=Q(100000))
        case = evaluate(slab_pt, pat)
        vec = case.modes.witness
        energy = quadratic_form(case.tangent, vec) if vec is not None else None
        traps_out.append(
            {
                "id": tid,
                "pattern": list(pat),
                "rise": fmt_q(rise_q),
                "dead": fmt_q(dead_q),
                "exact_inertia": list(case.modes.inertia),
                "mode_vector": [fmt_q(v) for v in vec] if vec is not None else None,
                "rayleigh_form": fmt_q(energy) if energy is not None else None,
            }
        )

    sylvester_out = run_sylvester_congruence_null(n_trials=24, seed=20261214)

    return {
        "schema": "schur_box_checkerboard_inertia.v1",
        "inertia_convention": ["n_pos", "n_zero", "n_neg"],
        "boxes": boxes_out,
        "boundary_traps": traps_out,
        "sylvester_congruence_null": sylvester_out,
    }


def main() -> int:
    payload = build_replay_payload()
    sys.stdout.write(json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
