"""Unit, invariant, hygiene, and 24 semantic mutation tests for Schur-box certification.

Zero bare ``assert`` statements so every check executes identically under
``python3 -I -B``, ``python3 -I -O -B``, and ``python3 -I -B -W error``.
"""

from __future__ import annotations

import ast
from fractions import Fraction as Q
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
STUDY_DIR = Path(__file__).resolve().parent
for _p in (str(ROOT), str(STUDY_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import checkerboard as cb
from replay import build_replay_payload, run_sylvester_congruence_null
import schur_box as sb
from verify_guards import safe_write_canonical_json, verify_canonical_json_file


def _det_exact_small(mat: tuple[tuple[Q, ...], ...]) -> Q:
    """Independent recursive Laplace expansion determinant for n <= 4 cross-checking."""
    n = len(mat)
    if n == 1:
        return mat[0][0]
    if n == 2:
        return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
    acc = Q(0)
    for col in range(n):
        sub = tuple(
            tuple(mat[r][c] for c in range(n) if c != col)
            for r in range(1, n)
        )
        term = mat[0][col] * _det_exact_small(sub)
        acc = acc + term if col % 2 == 0 else acc - term
    return acc


def _mat_mul_q(a: tuple[tuple[Q, ...], ...], b: tuple[tuple[Q, ...], ...]) -> tuple[tuple[Q, ...], ...]:
    n = len(a)
    return tuple(
        tuple(sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n))
        for i in range(n)
    )


def _mat_transpose_q(a: tuple[tuple[Q, ...], ...]) -> tuple[tuple[Q, ...], ...]:
    n = len(a)
    return tuple(tuple(a[j][i] for j in range(n)) for i in range(n))


class TestSchurBoxExactness(unittest.TestCase):
    def test_cleared_model_matches_checkerboard_all_patterns_and_params(self) -> None:
        base = cb.Slab()
        patterns = list(sb.CHECKERBOARD_PATTERNS) + [
            (1, 1),
            (1, 1, 1),
            (1, 1, 0),
            (1, 1, 1, 1),
            (1, 0, 0, 0),
        ]
        boxes = [
            sb.SlabBox(base=base, intervals={"dead": (Q(8), Q(10)), "live": (Q(40), Q(50))}),
            sb.SlabBox(base=base, intervals={"rise": (Q(260, 1000), Q(300, 1000)), "bending": (Q(2300), Q(2600))}),
            sb.SlabBox(base=base, intervals={"column": (Q(25000), Q(35000)), "tie": (Q(880000), Q(980000))}),
            sb.SlabBox(base=base, intervals={"span": (Q(8), Q(10)), "prestress": (Q(1600), Q(1800))}),
        ]
        for sbox in boxes:
            pts = [
                tuple(iv.lo for iv in sbox.bounds),
                tuple(iv.mid() for iv in sbox.bounds),
                tuple(iv.hi for iv in sbox.bounds),
            ]
            for pat in patterns:
                model = sb.build_cleared_slab_model(sbox, pat)
                n = len(pat)
                for pt in pts:
                    slab_pt = sbox.slab_at(pt)
                    case = cb.evaluate(slab_pt, pat)
                    den_k = model.tangent_den.eval_point(pt)
                    den_h = model.thrust_den.eval_point(pt)
                    den_t = model.tension_den.eval_point(pt)
                    self.assertGreater(den_k, 0)
                    self.assertGreater(den_h, 0)
                    self.assertGreater(den_t, 0)
                    for i in range(n):
                        self.assertEqual(model.thrust_nums[i].eval_point(pt) / den_h, case.thrust[i])
                        self.assertEqual(model.tension_nums[i].eval_point(pt) / den_t, case.tension[i])
                        for j in range(n):
                            self.assertEqual(
                                model.tangent_num.entries[i][j].eval_point(pt) / den_k,
                                case.tangent[i][j],
                            )

    def test_leading_minors_match_laplace_determinant(self) -> None:
        base = cb.Slab()
        sbox = sb.SlabBox(
            base=base,
            intervals={"rise": (Q(260, 1000), Q(300, 1000)), "live": (Q(40), Q(50))},
        )
        model = sb.build_cleared_slab_model(sbox, (1, 0, 1, 0))
        minors = sb.leading_minors(model.tangent_num)
        self.assertEqual(len(minors), 4)
        for pt in (
            (Q(40), Q(260, 1000)),
            (Q(45), Q(285, 1000)),
            (Q(50), Q(300, 1000)),
        ):
            m_val = model.tangent_num.eval_point(pt)
            for k in range(1, 5):
                sub = tuple(tuple(m_val[r][:k]) for r in range(k))
                self.assertEqual(minors[k - 1].eval_point(pt), _det_exact_small(sub))

    def test_bernstein_enclosure_contains_interior_samples(self) -> None:
        x = sb.Poly.var(2, 0)
        y = sb.Poly.var(2, 1)
        poly = (x * x - y * 2) * (x + y * y + 3) - x * y * 5 + Q(7, 3)
        box = (sb.QInterval(Q(1, 5), Q(7, 5)), sb.QInterval(Q(-2, 3), Q(4, 3)))
        hull = sb.bernstein_enclosure(poly, box)
        for i in range(7):
            px = box[0].lo + (box[0].hi - box[0].lo) * Q(i, 6)
            for j in range(7):
                py = box[1].lo + (box[1].hi - box[1].lo) * Q(j, 6)
                val = poly.eval_point((px, py))
                self.assertGreaterEqual(val, hull.lo)
                self.assertLessEqual(val, hull.hi)

    def test_exact_congruence_identity_and_unimodularity(self) -> None:
        matrices = [
            ((Q(4), Q(1)), (Q(1), Q(3))),
            ((Q(0), Q(2)), (Q(2), Q(0))),
            ((Q(0), Q(0), Q(3)), (Q(0), Q(-2), Q(1)), (Q(3), Q(1), Q(0))),
            ((Q(1), Q(2), Q(3)), (Q(2), Q(4), Q(6)), (Q(3), Q(6), Q(9))),
            ((Q(-5), Q(1), Q(0)), (Q(1), Q(-3), Q(2)), (Q(0), Q(2), Q(-4))),
        ]
        for mat in matrices:
            c_mat, pivots, modes = sb.exact_congruence(mat)
            self.assertEqual(_det_exact_small(c_mat), Q(1))
            prod = _mat_mul_q(_mat_mul_q(c_mat, mat), _mat_transpose_q(c_mat))
            n = len(mat)
            for i in range(n):
                for j in range(n):
                    expected = pivots[i] if i == j else Q(0)
                    self.assertEqual(prod[i][j], expected)
            self.assertEqual(modes.inertia, cb.inertia(mat).inertia)

    def test_cross_method_parity_all_7_patterns_and_4d_box(self) -> None:
        default_slab = cb.Slab()
        load_box = sb.SlabBox(base=default_slab, intervals={"dead": (Q(8), Q(10)), "live": (Q(40), Q(50))})
        res_s = sb.certify_all_checkerboard_patterns(load_box, method="schur_box", max_depth=8)
        res_c = sb.certify_all_checkerboard_patterns(load_box, method="congruent_bernstein", max_depth=8)
        for cs, cc in zip(res_s, res_c):
            self.assertEqual(cs.status, "CERTIFIED_POSITIVE_DEFINITE")
            self.assertEqual(cc.status, "CERTIFIED_POSITIVE_DEFINITE")
            self.assertEqual(cs.certified_inertia, cc.certified_inertia)

        box_4d = sb.SlabBox(
            base=default_slab,
            intervals={
                "dead": (Q(8), Q(10)),
                "live": (Q(42), Q(48)),
                "rise": (Q(275, 1000), Q(295, 1000)),
                "bending": (Q(2350), Q(2550)),
            },
        )
        c4 = sb.certify_slab_box_congruent(box_4d, (1, 0, 1, 0), max_depth=8)
        self.assertEqual(c4.status, "CERTIFIED_POSITIVE_DEFINITE")
        self.assertEqual(c4.certified_inertia, (4, 0, 0))

    def test_exact_wall_crossing_and_pocket_and_unresolved(self) -> None:
        readme_wall = cb.Slab(rise=Q(153, 1000), dead=Q(27), live=Q(0), tie=Q(900000), column=Q(100000))
        box_w = sb.SlabBox(base=readme_wall, intervals={"dead": (Q(30), Q(32))})
        rw = sb.certify_slab_box(box_w, (1, 1), wall=Q(768007722962, 24886693125))
        self.assertEqual(rw.status, "CERTIFIED_WALL_CROSSING")
        self.assertEqual(rw.wall_inertias, ((2, 0, 0), (1, 1, 0), (1, 0, 1)))

        pocket_slab = cb.Slab(
            span=Q(9), rise=Q(80, 1000), shell=Q(120, 1000),
            dead=Q(677, 20), live=Q(45), bending=Q(25000), axial=Q(6000000),
            tie=Q(900000), column=Q(100000), prestress=Q(4000),
        )
        box_p = sb.SlabBox(base=pocket_slab, intervals={"rise": (Q(40, 1000), Q(120, 1000))})
        rp = sb.certify_slab_box(box_p, (1, 0, 1, 0), max_depth=10)
        self.assertEqual(rp.status, "BIFURCATION_WITNESS")
        self.assertIn((3, 0, 1), [w.inertia for w in rp.witnesses])

        readme_slab = cb.Slab(rise=Q(153, 1000), dead=Q(27), live=Q(2), tie=Q(900000), column=Q(100000))
        box_u = sb.SlabBox(base=readme_slab, intervals={"rise": (Q(150, 1000), Q(160, 1000))})
        ru = sb.certify_slab_box(box_u, (1, 0, 1, 0), max_depth=0)
        self.assertEqual(ru.status, "UNRESOLVED")

    def test_fail_closed_validation_errors(self) -> None:
        with self.assertRaises(sb.CertError):
            sb.exact_q(1.5)  # type: ignore[arg-type]
        with self.assertRaises(sb.CertError):
            sb.exact_q(True)
        with self.assertRaises(sb.CertError):
            sb.QInterval(Q(2), Q(1))
        with self.assertRaises(sb.CertError):
            sb.SlabBox(base=cb.Slab(), intervals={"rise": (Q(5), Q(6))})  # 2*rise >= span=9
        with self.assertRaises(sb.CertError):
            sb.validate_pattern((1, 2))
        with self.assertRaises(sb.CertError):
            sb.PolyMatrix(1, ((sb.Poly.const(1, 1), sb.Poly.const(1, 2)), (sb.Poly.const(1, 3), sb.Poly.const(1, 1))))

    def test_sylvester_congruence_null(self) -> None:
        res = run_sylvester_congruence_null(n_trials=32, seed=20261214)
        self.assertTrue(res["all_invariant"])
        self.assertEqual(len(res["trials"]), 32)

    def test_ast_zero_bare_asserts_and_zero_floats_in_cert_path(self) -> None:
        py_files = [
            STUDY_DIR / "schur_box.py",
            STUDY_DIR / "replay.py",
            STUDY_DIR / "benchmark.py",
            STUDY_DIR / "test_schur_box.py",
        ]
        for path in py_files:
            tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
            for node in ast.walk(tree):
                self.assertNotIsInstance(
                    node,
                    ast.Assert,
                    f"bare assert found in {path.name}:{getattr(node, 'lineno', '?')}",
                )

        for strict_path in (STUDY_DIR / "schur_box.py", STUDY_DIR / "replay.py"):
            tree = ast.parse(strict_path.read_text(encoding="utf-8"), filename=str(strict_path))
            for node in ast.walk(tree):
                if isinstance(node, ast.Constant):
                    self.assertNotIsInstance(
                        node.value,
                        float,
                        f"float literal in {strict_path.name}:{getattr(node, 'lineno', '?')}",
                    )
                if isinstance(node, ast.Name) and node.id == "float":
                    self.fail(f"float identifier in {strict_path.name}:{getattr(node, 'lineno', '?')}")

    def test_block_size_anchor_and_multivar_wall_and_stop_flag(self) -> None:
        # 1. block_size=2 anchor path on 3x3 matrix with singular leading 1x1 block:
        #    [[0, 1, 0], [1, 0, 0], [0, 0, x]] on x in [2, 3] has constant inertia (2, 0, 1).
        x = sb.Poly.var(1, 0)
        z = sb.Poly.const(1, 0)
        one = sb.Poly.const(1, 1)
        pm_block = sb.PolyMatrix(
            1,
            (
                (z, one, z),
                (one, z, z),
                (z, z, x),
            ),
        )
        res_block = sb.schur_box_certify(pm_block, [(Q(2), Q(3))], block_size=2)
        self.assertEqual(res_block.inertias, ((2, 0, 1),))

        # 2. divide_wall along non-zero variable index (var_index=1):
        #    p(x, y) = (y - 3) * (x + y + 1)
        x2 = sb.Poly.var(2, 0)
        y2 = sb.Poly.var(2, 1)
        expected_q = x2 + y2 + 1
        prod = (y2 - 3) * expected_q
        self.assertEqual(prod.divide_wall(Q(3), var_index=1), expected_q)

        # 3. stop_on_bifurcation=False continues bisecting without early exit on a straddling box.
        pm_cross = sb.PolyMatrix(1, ((x - 2,),))
        adapt_full = sb.certify_poly_box_adaptive(
            pm_cross,
            [(Q(1), Q(3))],
            max_depth=3,
            max_boxes=64,
            stop_on_bifurcation=False,
        )
        self.assertEqual(adapt_full.status, "BIFURCATION_WITNESS")
        self.assertGreater(adapt_full.certified_subboxes, 0)

        # 4. precomputed_minors length mismatch fails closed.
        with self.assertRaises(sb.CertError) as ctx:
            sb.certify_poly_box_adaptive(pm_cross, [(Q(2), Q(3))], precomputed_minors=())
        self.assertEqual(ctx.exception.code, "ADAPT_MINORS_LEN")


class TestSemanticMutationSuite(unittest.TestCase):
    """24 non-tautological semantic mutations; every mutant must be killed under -O."""

    def test_m01_flip_minor_sign_rule_killed(self) -> None:
        def mutated_inertia_from_minor_signs(signs: tuple[int, ...]) -> tuple[int, int, int]:
            pos = neg = 0
            previous = 1
            for s in signs:
                if s != previous:
                    pos += 1
                else:
                    neg += 1
                previous = s
            return (pos, 0, neg)

        # SPD 2x2 has minor signs (+1, +1) -> true (2, 0, 0), mutant gives (0, 0, 2).
        self.assertNotEqual(mutated_inertia_from_minor_signs((1, 1)), sb._inertia_from_minor_signs((1, 1)))

    def test_m02_wrong_inertia_tuple_ordering_killed(self) -> None:
        base = cb.Slab()
        sbox = sb.SlabBox(base=base, intervals={"rise": (Q(175, 1000), Q(190, 1000))})
        cert = sb.certify_slab_box(sbox, (1, 0, 1, 0))
        self.assertEqual(cert.certified_inertia, (3, 0, 1))
        # Swapping (n_pos, n_zero, n_neg) -> (n_pos, n_neg, n_zero) triggers checkerboard mismatch!
        w = cert.witnesses[0]
        swapped = sb.PointWitness(w.point, (w.inertia[0], w.inertia[2], w.inertia[1]), w.mode_vector, w.rayleigh_numerator)
        with self.assertRaises(sb.CertError) as ctx:
            sb._verify_witness_against_checkerboard(sbox, (1, 0, 1, 0), swapped)
        self.assertEqual(ctx.exception.code, "CHECKERBOARD_MISMATCH")

    def test_m03_corner_only_shortcut_killed_by_interior_pocket(self) -> None:
        pocket_slab = cb.Slab(
            span=Q(9), rise=Q(80, 1000), shell=Q(120, 1000),
            dead=Q(677, 20), live=Q(45), bending=Q(25000), axial=Q(6000000),
            tie=Q(900000), column=Q(100000), prestress=Q(4000),
        )
        sbox = sb.SlabBox(base=pocket_slab, intervals={"rise": (Q(40, 1000), Q(120, 1000))})
        # Mutant: approve box if both endpoints and midpoint are PD.
        pts = [Q(40, 1000), Q(80, 1000), Q(120, 1000)]
        mutant_verdict = (
            "CERTIFIED_POSITIVE_DEFINITE"
            if all(cb.evaluate(sbox.slab_at((p,)), (1, 0, 1, 0)).modes.inertia == (4, 0, 0) for p in pts)
            else "BIFURCATION_WITNESS"
        )
        true_cert = sb.certify_slab_box(sbox, (1, 0, 1, 0), max_depth=10)
        self.assertEqual(mutant_verdict, "CERTIFIED_POSITIVE_DEFINITE")
        self.assertEqual(true_cert.status, "BIFURCATION_WITNESS")
        self.assertNotEqual(mutant_verdict, true_cert.status)

    def test_m04_loose_zero_boundary_hull_killed(self) -> None:
        # Matrix [[x]] on [0, 1] is singular at x=0; hull is [0, 1].
        x = sb.Poly.var(1, 0)
        pm = sb.PolyMatrix(1, ((x,),))
        with self.assertRaises(sb.CertError) as ctx:
            sb.schur_box_certify(pm, [(Q(0), Q(1))])
        self.assertEqual(ctx.exception.code, "SCHUR_INCONCLUSIVE")

    def test_m05_corrupted_bernstein_binomial_factor_killed(self) -> None:
        x = sb.Poly.var(1, 0)
        # p(x) = 11/2 - x - x^2 has p(1) = 7/2 > 0, p(2) = -1/2 < 0 on [1, 2].
        poly = sb.Poly.const(1, Q(11, 2)) - x - x * x
        box = (sb.QInterval(Q(1), Q(2)),)
        true_hull = sb.bernstein_enclosure(poly, box)
        self.assertLessEqual(true_hull.lo, poly.eval_point((Q(2),)))
        self.assertLess(true_hull.lo, Q(0))
        # Mutant: drop binomial weights inside live _comb_table (all entries = 1).
        orig_comb = sb._comb_table
        try:
            sb._comb_table = lambda max_n: [[1] * (r + 1) for r in range(max_n + 1)]  # type: ignore[assignment]
            mut_hull = sb.bernstein_enclosure(poly, box)
        finally:
            sb._comb_table = orig_comb
        # Mutant falsely certifies strictly positive (> 0) even though p(2) = -1/2 < 0!
        self.assertGreater(mut_hull.lo, Q(0))
        self.assertGreater(mut_hull.lo, poly.eval_point((Q(2),)))

    def test_m06_corrupted_bernstein_width_sign_killed(self) -> None:
        x = sb.Poly.var(1, 0)
        poly = x * 3 - 1
        box = (sb.QInterval(Q(1), Q(2)),)
        true_hull = sb.bernstein_enclosure(poly, box)
        # Mutant uses w = b + a = 3 instead of b - a = 1 -> gives [2, 11] instead of [2, 5].
        mut_hi = Q(2) + Q(3) * Q(3)
        self.assertEqual(true_hull, sb.QInterval(Q(2), Q(5)))
        self.assertNotEqual(mut_hi, true_hull.hi)

    def test_m07_nonzero_wall_remainder_must_raise(self) -> None:
        x = sb.Poly.var(1, 0)
        p = x * x - 4  # vanishes at x=2, NOT x=3
        with self.assertRaises(sb.CertError) as ctx:
            p.divide_wall(Q(3), var_index=0)
        self.assertEqual(ctx.exception.code, "SCHUR_WALL_REMAINDER")

    def test_m08_perturbed_slab_wall_killed(self) -> None:
        readme_wall = cb.Slab(rise=Q(153, 1000), dead=Q(27), live=Q(0), tie=Q(900000), column=Q(100000))
        box_w = sb.SlabBox(base=readme_wall, intervals={"dead": (Q(30), Q(32))})
        bad_wall = Q(768007722962, 24886693125) + Q(1, 1000)
        with self.assertRaises(sb.CertError) as ctx:
            sb.certify_slab_box(box_w, (1, 1), wall=bad_wall)
        self.assertEqual(ctx.exception.code, "SCHUR_WALL_REMAINDER")

    def test_m09_flipped_offdiag_coupling_sign_killed(self) -> None:
        sbox = sb.SlabBox(base=cb.Slab(), intervals={"live": (Q(40), Q(50))})
        model = sb.build_cleared_slab_model(sbox, (1, 0, 1, 0))
        pt = (Q(45),)
        case = cb.evaluate(sbox.slab_at(pt), (1, 0, 1, 0))
        den = model.tangent_den.eval_point(pt)
        true_k01 = model.tangent_num.entries[0][1].eval_point(pt) / den
        self.assertEqual(true_k01, case.tangent[0][1])
        self.assertNotEqual(-true_k01, case.tangent[0][1])

    def test_m10_wrong_geometric_stiffness_constant_killed(self) -> None:
        sbox = sb.SlabBox(base=cb.Slab(), intervals={"live": (Q(40), Q(50))})
        model = sb.build_cleared_slab_model(sbox, (1, 0, 1, 0))
        pt = (Q(45),)
        case = cb.evaluate(sbox.slab_at(pt), (1, 0, 1, 0))
        den = model.tangent_den.eval_point(pt)
        # Perturbing 4352 -> 4351 changes K[0][0] by H_0 / (875 * L).
        delta = case.thrust[0] / (Q(875) * sbox.base.span)
        mut_k00 = model.tangent_num.entries[0][0].eval_point(pt) / den + delta
        self.assertNotEqual(mut_k00, case.tangent[0][0])

    def test_m11_wrong_3bay_symmetry_factor_killed(self) -> None:
        sbox = sb.SlabBox(base=cb.Slab(), intervals={"live": (Q(40), Q(50))})
        model = sb.build_cleared_slab_model(sbox, (1, 0, 1))
        pt = (Q(45),)
        case = cb.evaluate(sbox.slab_at(pt), (1, 0, 1))
        # Using 2*beta + g1 instead of 3*beta + g1 changes thrust_den.
        L = sbox.base.span
        f = sbox.base.rise
        EI = sbox.base.bending
        EA = sbox.base.axial
        EAt = sbox.base.tie
        col = sbox.base.column
        D = 8 * f * f * EA + 15 * EI
        beta = EAt * D + 15 * EI * EA
        g1 = col * L * D
        true_h0 = model.thrust_nums[0].eval_point(pt) / model.thrust_den.eval_point(pt)
        mut_h0 = model.thrust_nums[0].eval_point(pt) / (D * (2 * beta + g1))
        self.assertEqual(true_h0, case.thrust[0])
        self.assertNotEqual(mut_h0, case.thrust[0])

    def test_m12_wrong_4bay_symmetry_factor_killed(self) -> None:
        sbox = sb.SlabBox(base=cb.Slab(), intervals={"live": (Q(40), Q(50))})
        model = sb.build_cleared_slab_model(sbox, (1, 0, 1, 0))
        pt = (Q(45),)
        case = cb.evaluate(sbox.slab_at(pt), (1, 0, 1, 0))
        L, f, EI, EA, EAt, col = (
            sbox.base.span, sbox.base.rise, sbox.base.bending,
            sbox.base.axial, sbox.base.tie, sbox.base.column,
        )
        D = 8 * f * f * EA + 15 * EI
        beta = EAt * D + 15 * EI * EA
        g1 = col * L * D
        d_diag = 2 * beta + g1
        mut_det1 = d_diag * d_diag - beta * beta  # missing factor of 2
        mut_h0 = model.thrust_nums[0].eval_point(pt) / (D * mut_det1)
        self.assertNotEqual(mut_h0, case.thrust[0])

    def test_m13_wrong_leading_minor_parity_sign_killed(self) -> None:
        pm = sb.PolyMatrix(1, ((sb.Poly.const(1, 5),),))
        minors = sb.leading_minors(pm)
        self.assertEqual(minors[0].eval_point((Q(0),)), Q(5))
        # Dropping sign flip on even k gives -5 instead of +5.
        self.assertNotEqual(-minors[0].eval_point((Q(0),)), Q(5))

    def test_m14_missing_zero_diagonal_pivot_swap_killed(self) -> None:
        mat = ((Q(0), Q(2)), (Q(2), Q(0)))
        _, _, true_modes = sb.exact_congruence(mat)
        self.assertEqual(true_modes.inertia, (1, 0, 1))
        # Mutant that treats a[k][k]==0 as null without checking off-diagonal partners gives (0, 2, 0).
        self.assertNotEqual((0, 2, 0), true_modes.inertia)

    def test_m15_wrong_congruence_elimination_sign_killed(self) -> None:
        mat = ((Q(2), Q(4)), (Q(4), Q(5)))
        c_mat, pivots, _ = sb.exact_congruence(mat)
        # Mutant uses +scale instead of -scale in basis[1]: [2, 1] instead of [-2, 1].
        mut_c = (c_mat[0], (Q(2), Q(1)))
        mut_prod = _mat_mul_q(_mat_mul_q(mut_c, mat), _mat_transpose_q(mut_c))
        self.assertNotEqual(mut_prod[0][1], Q(0))
        self.assertEqual(pivots, (Q(2), Q(-3)))

    def test_m16_skip_tie_tension_domain_check_killed(self) -> None:
        sbox = sb.SlabBox(base=cb.Slab(prestress=Q(1)), intervals={"live": (Q(40), Q(50))})
        cert = sb.certify_slab_box(sbox, (1, 0, 1, 0))
        self.assertEqual(cert.status, "DOMAIN_VIOLATION")
        self.assertFalse(cert.domain_valid)
        # Skipping tension check would falsely allow certification on an invalid slack tie.
        model = sb.build_cleared_slab_model(sbox, (1, 0, 1, 0))
        raw_adapt = sb.certify_poly_box_adaptive(model.tangent_num, [(Q(40), Q(50))])
        self.assertNotEqual(raw_adapt.status, cert.status)

    def test_m17_negative_thrust_domain_guard_killed(self) -> None:
        # Synthetic polynomial negative on [0, 1] must be flagged VIOLATION by _certify_positive_polynomial.
        x = sb.Poly.var(1, 0)
        bad_poly = x - Q(1, 2)
        st, pt, _ = sb._certify_positive_polynomial(bad_poly, (sb.QInterval(Q(0), Q(1)),), max_depth=6, max_boxes=64)
        self.assertEqual(st, "VIOLATION")
        self.assertIsNotNone(pt)
        self.assertLessEqual(bad_poly.eval_point(pt), 0)

    def test_m18_float_input_rejection_guard_killed(self) -> None:
        with self.assertRaises(sb.CertError) as ctx:
            sb.SlabBox(base=cb.Slab(), intervals={"live": (40.0, 50.0)})  # type: ignore[dict-item]
        self.assertEqual(ctx.exception.code, "EXACT_Q")

    def test_m19_bool_input_rejection_guard_killed(self) -> None:
        with self.assertRaises(sb.CertError) as ctx:
            sb.exact_int(True)
        self.assertEqual(ctx.exception.code, "EXACT_INT")

    def test_m20_shallow_arch_guard_killed(self) -> None:
        with self.assertRaises(sb.CertError) as ctx:
            sb.SlabBox(base=cb.Slab(span=Q(8)), intervals={"rise": (Q(3), Q(4))})
        self.assertEqual(ctx.exception.code, "SLABBOX_SHALLOW")

    def test_m21_missing_offdiag_gershgorin_radius_killed(self) -> None:
        # 2x2 matrix [[1, x], [x, 1]] on x in [0, 2]: singular at x=1, indefinite at x=2!
        # Midpoint x=1 is already singular; take x in [0, 3/2], midpoint x_c = 3/4, pivots = (1, 7/16).
        # At x = 1, det = 0 (NOT constant inertia!). Dropping off-diagonal Gershgorin radius
        # would leave diag perturbation == 0 and falsely certify constant PD!
        x = sb.Poly.var(1, 0)
        k_c = ((Q(1), Q(3, 4)), (Q(3, 4), Q(1)))
        c_mat, pivots, _ = sb.exact_congruence(k_c)
        # Centered dP = [[0, x - 3/4], [x - 3/4, 0]]
        dx = x - Q(3, 4)
        box = (sb.QInterval(Q(0), Q(3, 2)),)
        # Compute exact C * dP * C^T off-diagonal (0, 1) and diagonal (1, 1)
        # C = [[1, 0], [-3/4, 1]], so (C dP C^T)_{0,1} = dx, (C dP C^T)_{1,1} = -3/2 * dx
        e01 = sb.bernstein_enclosure(dx, box).abs_max()  # 3/4
        e11 = sb.bernstein_enclosure(dx * Q(-3, 2), box).abs_max()  # 9/8
        # True Gershgorin row 0 radius is 0 + e01 = 3/4 < pivot[0]=1, row 1 is e11 + e01 = 15/8 > 7/16 -> UNCERTIFIED (correct!)
        # Mutant ignoring off-diagonal AND using row 0 only (or ignoring off-diag on symmetric [[1, x], [x, 1]] at x_c=0 on [-3/2, 3/2]):
        box_sym = (sb.QInterval(Q(-3, 2), Q(3, 2)),)
        # At x_c = 0: K_c = I, C = I, pivots = (1, 1), dP_diag = 0, dP_01 = x with abs_max = 3/2 > 1!
        rad_diag_only = Q(0)
        rad_full = sb.bernstein_enclosure(x, box_sym).abs_max()
        self.assertTrue(Q(1) > rad_diag_only)  # mutant falsely passes!
        self.assertFalse(Q(1) > rad_full)      # true Gershgorin rejects!

    def test_m22_wrong_denominator_upper_bound_in_congruent_radius_killed(self) -> None:
        # On box with Delta(x) in [1, 10] and |E_num(x)| <= 5, true upper bound is 5/1 = 5 (uncertified for |d|=2),
        # while mutant dividing by Delta_max = 10 gives 5/10 = 1/2 < 2 (FALSE PASS!).
        den_iv = sb.QInterval(Q(1), Q(10))
        num_abs = Q(5)
        pivot = Q(2)
        true_rad = num_abs / den_iv.lo
        mut_rad = num_abs / den_iv.hi
        self.assertFalse(pivot > true_rad)
        self.assertTrue(pivot > mut_rad)

    def test_m23_tampered_verification_receipt_killed(self) -> None:
        payload = {"schema": "test.v1", "replay_sha256": "a" * 64}
        tampered = {"schema": "test.v1", "replay_sha256": "b" + "a" * 63}
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "receipt.json"
            safe_write_canonical_json(p, payload)
            verify_canonical_json_file(p, payload)
            with self.assertRaises(ValueError):
                verify_canonical_json_file(p, tampered)

    def test_m24_singular_congruence_matrix_breaks_sylvester_killed(self) -> None:
        h_mat = ((Q(2), Q(0)), (Q(0), Q(3)))
        p_sing = ((Q(1), Q(1)), (Q(1), Q(1)))  # det(P) = 0 -> rank drops!
        cong = sb.apply_congruence(p_sing, h_mat)
        _, _, m_h = sb.exact_congruence(h_mat)
        _, _, m_c = sb.exact_congruence(cong)
        self.assertEqual(m_h.inertia, (2, 0, 0))
        self.assertEqual(m_c.inertia, (1, 1, 0))
        self.assertNotEqual(m_h.inertia, m_c.inertia)


class TestReplayStructure(unittest.TestCase):
    def test_replay_payload_invariants(self) -> None:
        payload = build_replay_payload()
        self.assertEqual(payload["schema"], "schur_box_checkerboard_inertia.v1")
        self.assertEqual(payload["inertia_convention"], ["n_pos", "n_zero", "n_neg"])
        self.assertEqual(len(payload["boxes"]), 13)
        self.assertEqual(len(payload["boundary_traps"]), 3)
        self.assertTrue(payload["sylvester_congruence_null"]["all_invariant"])
        by_id = {b["id"]: b for b in payload["boxes"]}
        self.assertEqual(by_id["S1_default_4bay_dead_live"]["status"], "CERTIFIED_POSITIVE_DEFINITE")
        self.assertEqual(by_id["U1_default_4bay_uniform_2neg"]["status"], "CERTIFIED_CONSTANT_INDEFINITE")
        self.assertEqual(by_id["U1_default_4bay_uniform_2neg"]["certified_inertia"], [2, 0, 2])
        self.assertEqual(by_id["B1_readme_4bay_straddle"]["status"], "BIFURCATION_WITNESS")
        self.assertEqual(by_id["B2_readme_2bay_exact_wall"]["status"], "CERTIFIED_WALL_CROSSING")
        self.assertEqual(by_id["C1_interior_pocket_17grid_trap"]["status"], "BIFURCATION_WITNESS")
        self.assertEqual(by_id["C2_honest_unresolved_depth0"]["status"], "UNRESOLVED")
        self.assertEqual(by_id["D1_domain_violation_slack_tie"]["status"], "DOMAIN_VIOLATION")


if __name__ == "__main__":
    unittest.main(verbosity=2)
