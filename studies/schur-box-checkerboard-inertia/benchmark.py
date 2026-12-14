"""Benchmark and deterministic receipt generator for Schur-box floor-slab inertia.

- ``--write-receipt`` writes the pure exact-Q ``verification_receipt.json`` using the
  repository's canonical JSON guard (``verify_guards.safe_write_canonical_json``).
- ``--check`` verifies ``verification_receipt.json`` byte-for-byte in constant time.
- ``--report`` runs live wall-clock comparisons against float64 sampled eigenvalues
  (``numpy.linalg.eigvalsh``) on safe boxes, the 17-point-grid-defeating interior
  buckling pocket, near-singular boundary sign-flip traps, and an ill-conditioned
  unimodular Sylvester congruence null.

Zero bare ``assert`` statements; all certification paths are pure exact-Q.
"""

from __future__ import annotations

import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
STUDY_DIR = Path(__file__).resolve().parent
for _p in (str(ROOT), str(STUDY_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from checkerboard import Slab, evaluate
from replay import build_replay_payload, fmt_q, run_sylvester_congruence_null
from schur_box import (
    SlabBox,
    apply_congruence,
    certify_all_checkerboard_patterns,
    certify_slab_box,
    certify_slab_box_congruent,
    exact_congruence,
    require_cert,
)
from verify_guards import safe_write_canonical_json, verify_canonical_json_file


RECEIPT_PATH = STUDY_DIR / "verification_receipt.json"


def build_deterministic_receipt() -> dict[str, Any]:
    """Build pure exact-Q deterministic verification receipt (no wall-clock timings)."""
    replay_payload = build_replay_payload()
    replay_bytes = (
        json.dumps(replay_payload, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode("utf-8")
    replay_sha256 = hashlib.sha256(replay_bytes).hexdigest()

    default_slab = Slab()

    # 1. Cross-verify all 7 checkerboard patterns over a 2D load box with both methods.
    load_box = SlabBox(base=default_slab, intervals={"dead": (Q(8), Q(10)), "live": (Q(40), Q(50))})
    all7_schur = certify_all_checkerboard_patterns(load_box, method="schur_box", max_depth=10)
    all7_cong = certify_all_checkerboard_patterns(load_box, method="congruent_bernstein", max_depth=10)
    all7_rows: list[dict[str, Any]] = []
    for cs, cc in zip(all7_schur, all7_cong):
        require_cert(
            cs.status == cc.status and cs.certified_inertia == cc.certified_inertia,
            "CROSS_METHOD_MISMATCH",
            f"pattern {cs.pattern}: schur={cs.status}/{cs.certified_inertia} vs cong={cc.status}/{cc.certified_inertia}",
        )
        all7_rows.append(
            {
                "pattern": list(cs.pattern),
                "status": cs.status,
                "certified_inertia": list(cs.certified_inertia) if cs.certified_inertia else None,
                "schur_subboxes": cs.certified_subboxes,
                "congruent_subboxes": cc.certified_subboxes,
            }
        )

    # 2. 4D simultaneous tolerance box via congruence-preconditioned Bernstein.
    box_4d = SlabBox(
        base=default_slab,
        intervals={
            "dead": (Q(8), Q(10)),
            "live": (Q(42), Q(48)),
            "rise": (Q(275, 1000), Q(295, 1000)),
            "bending": (Q(2350), Q(2550)),
        },
    )
    cert_4d = certify_slab_box_congruent(box_4d, (1, 0, 1, 0), max_depth=10)
    require_cert(
        cert_4d.status == "CERTIFIED_POSITIVE_DEFINITE" and cert_4d.certified_inertia == (4, 0, 0),
        "BOX4D_FAILED",
        f"unexpected 4D result: {cert_4d.status} {cert_4d.certified_inertia}",
    )

    # 3. Exact 17-point uniform grid vs Schur-box + congruent Bernstein on narrow buckling pocket.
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
    grid17_inertias = [
        list(evaluate(Slab(
            span=pocket_slab.span,
            rise=Q(40 + 5 * k, 1000),
            shell=pocket_slab.shell,
            dead=pocket_slab.dead,
            live=pocket_slab.live,
            bending=pocket_slab.bending,
            axial=pocket_slab.axial,
            tie=pocket_slab.tie,
            column=pocket_slab.column,
            prestress=pocket_slab.prestress,
        ), (1, 0, 1, 0)).modes.inertia)
        for k in range(17)
    ]
    grid17_all_pd = all(t == [4, 0, 0] for t in grid17_inertias)
    require_cert(grid17_all_pd, "POCKET_GRID17", "expected all 17 uniform 5 mm grid points to be PD")
    pocket_box = SlabBox(base=pocket_slab, intervals={"rise": (Q(40, 1000), Q(120, 1000))})
    pocket_schur = certify_slab_box(pocket_box, (1, 0, 1, 0), max_depth=10)
    pocket_cong = certify_slab_box_congruent(pocket_box, (1, 0, 1, 0), max_depth=10)
    require_cert(
        pocket_schur.status == "BIFURCATION_WITNESS" and pocket_cong.status == "BIFURCATION_WITNESS",
        "POCKET_MISS",
        "both exact methods must detect the interior buckling pocket",
    )

    # 4. Extended 100-trial exact-Q Sylvester congruence null.
    syl100 = run_sylvester_congruence_null(n_trials=100, seed=20261214)
    require_cert(syl100["all_invariant"], "SYLVESTER100_FAIL", "100-trial Sylvester null failed")

    # 5. Summary of all 13 deterministic replay box cases.
    box_summary = [
        {
            "id": b["id"],
            "status": b["status"],
            "certified_inertia": b["certified_inertia"],
            "wall_inertias": b["wall_inertias"],
            "certified_subboxes": b["certified_subboxes"],
            "max_depth_reached": b["max_depth_reached"],
        }
        for b in replay_payload["boxes"]
    ]

    return {
        "schema": "schur_box_verification_receipt.v1",
        "inertia_convention": ["n_pos", "n_zero", "n_neg"],
        "replay_sha256": replay_sha256,
        "replay_box_count": len(box_summary),
        "replay_box_summary": box_summary,
        "all_7_checkerboard_patterns_default_load_box": all7_rows,
        "high_dim_4d_tolerance_box": {
            "var_names": list(cert_4d.var_names),
            "bounds": [[fmt_q(lo), fmt_q(hi)] for lo, hi in cert_4d.bounds],
            "method": cert_4d.method,
            "status": cert_4d.status,
            "certified_inertia": list(cert_4d.certified_inertia) if cert_4d.certified_inertia else None,
            "certified_subboxes": cert_4d.certified_subboxes,
            "max_depth_reached": cert_4d.max_depth_reached,
        },
        "interior_buckling_pocket_case": {
            "rise_interval_m": ["1/25", "3/25"],
            "uniform_17pt_grid_all_positive_definite": grid17_all_pd,
            "schur_box_status": pocket_schur.status,
            "schur_box_witness_points": [
                {"point": [fmt_q(v) for v in w.point], "inertia": list(w.inertia)}
                for w in pocket_schur.witnesses
            ],
            "congruent_bernstein_status": pocket_cong.status,
            "congruent_bernstein_witness_points": [
                {"point": [fmt_q(v) for v in w.point], "inertia": list(w.inertia)}
                for w in pocket_cong.witnesses
            ],
        },
        "boundary_trap_exact_inertias": [
            {
                "id": tr["id"],
                "rise": tr["rise"],
                "dead": tr["dead"],
                "exact_inertia": tr["exact_inertia"],
            }
            for tr in replay_payload["boundary_traps"]
        ],
        "sylvester_null_100_trials": {
            "n_trials": syl100["n_trials"],
            "seed": syl100["seed"],
            "all_invariant": syl100["all_invariant"],
        },
    }


def _f64_assemble_and_eig(slab: Slab, pat: tuple[int, ...]) -> tuple[float, tuple[int, int, int]]:
    import numpy as np

    L = float(slab.span)
    f = float(slab.rise)
    wd = float(slab.dead)
    wl = float(slab.live)
    EI = float(slab.bending)
    EA = float(slab.axial)
    EAt = float(slab.tie)
    c = float(slab.column)
    n = len(pat)
    w = np.array([wd + wl if b else wd for b in pat], dtype=np.float64)
    D = 8.0 * f * f * EA + 15.0 * EI
    h0 = (f * EA * L * L / D) * w
    if n > 1:
        B = np.zeros((n, n - 1), dtype=np.float64)
        for j in range(n - 1):
            B[j, j] = 1.0
            B[j + 1, j] = -1.0
        beta = EAt * D + 15.0 * EI * EA
        g1 = c * L * D
        P1 = beta * (B.T @ B) + g1 * np.eye(n - 1)
        x = np.linalg.solve(P1, B.T @ w)
        H = h0 - (15.0 * EI * EA * f * EA * L * L / D) * (B @ x)
        P2 = (EA + EAt) * (B.T @ B) + c * L * np.eye(n - 1)
        K_el = ((30720.0 * EI + 16384.0 * f * f * EA) / (625.0 * L**3)) * np.eye(n) - (
            (16384.0 * f * f * EA * EA) / (625.0 * L**3)
        ) * (B @ np.linalg.solve(P2, B.T))
    else:
        H = h0
        K_el = np.array([[(30720.0 * EI + 16384.0 * f * f * EA) / (625.0 * L**3)]], dtype=np.float64)
    K = K_el - (4352.0 / (875.0 * L)) * np.diag(H)
    K = 0.5 * (K + K.T)
    eigs = np.linalg.eigvalsh(K)
    pos = int(np.sum(eigs > 0.0))
    neg = int(np.sum(eigs < 0.0))
    return float(eigs[0]), (pos, n - pos - neg, neg)


def run_live_benchmark(c_bin: str | None = None) -> dict[str, Any]:
    """Run live exact-Q vs float64 timing and sign-flip benchmark (not byte-pinned)."""
    import numpy as np

    default_slab = Slab()
    box_s1 = SlabBox(base=default_slab, intervals={"dead": (Q(8), Q(10)), "live": (Q(40), Q(50))})
    box_s2 = SlabBox(
        base=default_slab,
        intervals={"rise": (Q(270, 1000), Q(300, 1000)), "live": (Q(40), Q(50))},
    )
    box_4d = SlabBox(
        base=default_slab,
        intervals={
            "dead": (Q(8), Q(10)),
            "live": (Q(42), Q(48)),
            "rise": (Q(275, 1000), Q(295, 1000)),
            "bending": (Q(2350), Q(2550)),
        },
    )

    timings: dict[str, float] = {}

    t0 = time.perf_counter()
    certify_slab_box(box_s1, (1, 0, 1, 0), max_depth=10)
    timings["py_schur_4bay_dead_live_ms"] = round((time.perf_counter() - t0) * 1e3, 3)

    t0 = time.perf_counter()
    certify_slab_box(box_s2, (1, 0, 1, 0), max_depth=10)
    timings["py_schur_4bay_rise_live_ms"] = round((time.perf_counter() - t0) * 1e3, 3)

    t0 = time.perf_counter()
    certify_slab_box_congruent(box_4d, (1, 0, 1, 0), max_depth=10)
    timings["py_congruent_4d_ms"] = round((time.perf_counter() - t0) * 1e3, 3)

    # Naive float64 11x11 grid on box_s2 (121 points; no guarantee between grid points)
    t0 = time.perf_counter()
    for i in range(11):
        for j in range(11):
            s_pt = Slab(rise=Q(270 + 3 * i, 1000), live=Q(40 + j))
            _f64_assemble_and_eig(s_pt, (1, 0, 1, 0))
    timings["f64_grid_121pt_rise_live_ms"] = round((time.perf_counter() - t0) * 1e3, 3)

    # Narrow interior pocket: 17-point float64 grid vs exact Schur-box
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
    pocket_box = SlabBox(base=pocket_slab, intervals={"rise": (Q(40, 1000), Q(120, 1000))})
    t0 = time.perf_counter()
    f64_grid17_min_eig = min(
        _f64_assemble_and_eig(
            Slab(
                span=pocket_slab.span,
                rise=Q(40 + 5 * k, 1000),
                shell=pocket_slab.shell,
                dead=pocket_slab.dead,
                live=pocket_slab.live,
                bending=pocket_slab.bending,
                axial=pocket_slab.axial,
                tie=pocket_slab.tie,
                column=pocket_slab.column,
                prestress=pocket_slab.prestress,
            ),
            (1, 0, 1, 0),
        )[0]
        for k in range(17)
    )
    timings["f64_grid17_pocket_ms"] = round((time.perf_counter() - t0) * 1e3, 3)

    t0 = time.perf_counter()
    r_pocket = certify_slab_box(pocket_box, (1, 0, 1, 0), max_depth=10)
    timings["py_schur_pocket_ms"] = round((time.perf_counter() - t0) * 1e3, 3)

    # Full replay Python vs optional C11 wall-clock
    t0 = time.perf_counter()
    build_replay_payload()
    timings["py_full_replay_ms"] = round((time.perf_counter() - t0) * 1e3, 3)

    if c_bin is not None:
        t0 = time.perf_counter()
        subprocess.run([c_bin], capture_output=True, check=True)
        timings["c11_full_replay_ms"] = round((time.perf_counter() - t0) * 1e3, 3)

    # Near-singular float64 boundary sign-flip table
    trap_rows: list[dict[str, Any]] = []
    for tid, rise_q, dead_q in (
        ("T1_false_safe_f160", Q(160, 1000), Q(94540658352371, 3125000000000)),
        ("T2_false_unstable_f155", Q(155, 1000), Q(13876383689149783, 500000000000000)),
        ("T3_false_safe_f153", Q(153, 1000), Q(13396864865328993, 500000000000000)),
    ):
        s = Slab(rise=rise_q, dead=dead_q, live=Q(2), tie=Q(900000), column=Q(100000))
        exact_case = evaluate(s, (1, 0, 1, 0))
        min_asm, in_asm = _f64_assemble_and_eig(s, (1, 0, 1, 0))
        k_q2f = np.array([[float(x) for x in row] for row in exact_case.tangent], dtype=np.float64)
        eigs_q2f = np.linalg.eigvalsh(k_q2f)
        in_q2f = (int(np.sum(eigs_q2f > 0.0)), int(np.sum(eigs_q2f == 0.0)), int(np.sum(eigs_q2f < 0.0)))
        trap_rows.append(
            {
                "id": tid,
                "exact_inertia": list(exact_case.modes.inertia),
                "f64_assembled_inertia": list(in_asm),
                "f64_assembled_min_eig": min_asm,
                "f64_assembled_flip": list(in_asm) != list(exact_case.modes.inertia),
                "f64_rounded_k_inertia": list(in_q2f),
                "f64_rounded_k_min_eig": float(eigs_q2f[0]),
                "f64_rounded_k_flip": list(in_q2f) != list(exact_case.modes.inertia),
            }
        )

    # Ill-conditioned unimodular Sylvester congruence comparison: P = (L U)^4 (det(P) = 1)
    # Exact-Q preserves inertia 24/24; float64 eigvalsh(P^T H P) loses invariance under scaling!
    rng_state = 20261214
    exact_sylv_ok = 0
    f64_sylv_ok = 0
    n_sylv = 24
    for t in range(n_sylv):
        dim = 4
        h_mat = [[Q(0) for _ in range(dim)] for _ in range(dim)]
        for i in range(dim):
            for j in range(i, dim):
                rng_state = (rng_state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                v = ((rng_state >> 33) % 11) - 5
                h_mat[i][j] = h_mat[j][i] = Q(v)
        # Build unimodular P = (L * U)^4 with det(P) = 1
        l_mat = [[1 if i == j else (3 if i > j else 0) for j in range(dim)] for i in range(dim)]
        u_mat = [[1 if i == j else (-3 if i < j else 0) for j in range(dim)] for i in range(dim)]
        lu = [[sum(l_mat[i][k] * u_mat[k][j] for k in range(dim)) for j in range(dim)] for i in range(dim)]
        p_int = [[1 if i == j else 0 for j in range(dim)] for i in range(dim)]
        for _ in range(4):
            p_int = [[sum(p_int[i][k] * lu[k][j] for k in range(dim)) for j in range(dim)] for i in range(dim)]
        p_q = [[Q(x) for x in row] for row in p_int]
        c_q = apply_congruence(p_q, h_mat)
        in_h = exact_congruence(h_mat)[2].inertia
        in_c = exact_congruence(c_q)[2].inertia
        if in_h == in_c:
            exact_sylv_ok += 1
        h_f = np.array([[float(x) for x in row] for row in h_mat], dtype=np.float64)
        p_f = np.array([[float(x) for x in row] for row in p_int], dtype=np.float64)
        c_f = p_f.T @ h_f @ p_f
        c_f = 0.5 * (c_f + c_f.T)
        eh = np.linalg.eigvalsh(h_f)
        ec = np.linalg.eigvalsh(c_f)
        in_hf = (int(np.sum(eh > 1e-12)), int(np.sum(np.abs(eh) <= 1e-12)), int(np.sum(eh < -1e-12)))
        in_cf = (int(np.sum(ec > 1e-12)), int(np.sum(np.abs(ec) <= 1e-12)), int(np.sum(ec < -1e-12)))
        if in_hf == in_cf and in_hf == in_h:
            f64_sylv_ok += 1

    require_cert(exact_sylv_ok == n_sylv, "SYLV_ILL_EXACT", "exact Sylvester congruence failed")

    return {
        "timings_ms": timings,
        "pocket_grid17_f64_min_eig": f64_grid17_min_eig,
        "pocket_schur_status": r_pocket.status,
        "boundary_traps": trap_rows,
        "ill_conditioned_sylvester_congruence": {
            "n_trials": n_sylv,
            "exact_q_invariant": exact_sylv_ok,
            "float64_invariant": f64_sylv_ok,
        },
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Schur-box checkerboard inertia receipt & benchmark.")
    parser.add_argument("--write-receipt", action="store_true", help="Write canonical verification_receipt.json.")
    parser.add_argument("--check", action="store_true", help="Verify verification_receipt.json byte-for-byte.")
    parser.add_argument("--report", action="store_true", help="Print live exact-Q vs float64 benchmark.")
    parser.add_argument("--c-bin", type=str, default=None, help="Optional compiled C11 oracle binary to time.")
    args = parser.parse_args(argv)

    if args.write_receipt:
        receipt = build_deterministic_receipt()
        sha = safe_write_canonical_json(RECEIPT_PATH, receipt)
        sys.stdout.write(f"Wrote {RECEIPT_PATH.name} sha256={sha}\n")
        return 0

    if args.check:
        receipt = build_deterministic_receipt()
        sha = verify_canonical_json_file(RECEIPT_PATH, receipt)
        sys.stdout.write(f"Verified {RECEIPT_PATH.name} sha256={sha}\n")
        return 0

    report = run_live_benchmark(c_bin=args.c_bin)
    sys.stdout.write(json.dumps(report, indent=2, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
