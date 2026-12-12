"""Static equilibrium, coupled modes and exact boundary regressions."""

import ast
from dataclasses import replace
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from checkerboard import Slab, certify, evaluate, inertia


def energy(matrix, v):
    return sum(x * k * y for x, row in zip(v, matrix) for k, y in zip(row, v))


class TestCheckerboard(unittest.TestCase):
    def test_zero_pivots_and_near_singular(self):
        tiny = Q(1, 10**70)
        for matrix, signs in (
            (((0, 1), (1, 0)), (1, 0, 1)),
            (((0, 3), (3, -6)), (1, 0, 1)),
            (((1, 2, 3), (2, 4, 6), (3, 6, 9)), (1, 2, 0)),
            (((0, 0, 0), (0, 0, 1), (0, 1, 0)), (1, 1, 1)),
            (((1, 1), (1, 1 - tiny)), (1, 0, 1)),
            (((1, 1), (1, 1 + tiny)), (2, 0, 0)),
        ):
            result = inertia(matrix)
            self.assertEqual(result.inertia, signs)
            if signs[2]:
                self.assertLess(energy(matrix, result.witness), 0)
            elif signs[1]:
                self.assertTrue(any(result.witness))
                for row in matrix:
                    self.assertEqual(sum(x * y for x, y in zip(row, result.witness)), 0)
            else:
                self.assertIsNone(result.witness)

    def test_support_equilibrium_and_compatibility(self):
        slab = Slab()
        L, f = slab.span, slab.rise
        for pattern in product((0, 1), repeat=4):
            case = evaluate(slab, pattern)
            displacement = 0
            previous = None
            for bit, h, t, spread in zip(pattern, case.thrust, case.tension, case.spread):
                if previous is not None:
                    self.assertEqual(previous - (h - t), displacement * slab.column)
                previous = h - t
                displacement += spread
                rigid = (slab.dead + slab.live * bit) * L**2 / (8 * f)
                self.assertEqual(spread, (rigid - h) * 8 * f**2 * L / (15 * slab.bending)
                                 - h * L / slab.axial)
                self.assertEqual(t, slab.prestress + slab.tie * spread / L)
            self.assertEqual(displacement, 0)
            if len(set(pattern)) == 1:
                self.assertFalse(any(case.spread))
        case = evaluate(slab, (1, 0))
        self.assertLess(case.thrust[0], evaluate(slab, (1,)).thrust[0])
        self.assertGreater(case.thrust[1], evaluate(slab, (0,)).thrust[0])
        for e in case.escapes:
            self.assertEqual(e.bay, 1)
            self.assertGreater(abs(e.eccentricity), slab.shell / 6)
        quarter, crown, other = case.escapes
        self.assertEqual(quarter.station, Q(1, 4))
        self.assertEqual(quarter.moment, other.moment)
        self.assertEqual(quarter.moment, 3 * crown.moment / 4)

    def test_crown_boundary_and_neutral_mode(self):
        s = Slab()
        f, L = s.rise, s.span
        kh = 15 * s.bending / (8 * f**2 * L)
        ka = s.axial / L
        limit = 6 * f * kh / ka
        tiny = Q(1, 10**60)
        self.assertTrue(evaluate(replace(s, shell=limit), (1,)).safe)
        fail = evaluate(replace(s, shell=limit - tiny), (1,))
        self.assertEqual([e.station for e in fail.escapes], [Q(1, 2)])
        kb = 6144 * s.bending / (125 * L**3)
        hcrit = (kb + ka * (128 * f / (25 * L))**2) * (875 * L) / 4352
        live = 8 * f * hcrit * (1 + kh / ka) / L**2 - s.dead
        neutral = evaluate(replace(s, live=live), (1,))
        self.assertFalse(neutral.safe)
        self.assertEqual(neutral.modes.inertia, (0, 1, 0))
        self.assertEqual(neutral.modes.witness, (1,))
        self.assertTrue(evaluate(replace(s, live=live - tiny), (1,)).safe)
        self.assertEqual(evaluate(replace(s, live=live + tiny), (1,)).modes.inertia, (0, 0, 1))

    def test_four_bay_negative_mode_with_every_diagonal_positive(self):
        s = Slab(rise=Q(153, 1000), dead=27, live=2, tie=900000, column=100000)
        report = certify(s)
        self.assertTrue(report.single.safe)
        self.assertEqual(report.failed_spans, (4,))
        self.assertFalse(report.safe)
        self.assertTrue(all(not case.escapes for case in report.alternating))
        self.assertEqual(len({case.pattern for case in report.alternating}), 6)
        for case in report.alternating[-2:]:
            self.assertEqual(case.modes.inertia, (3, 0, 1))
            self.assertTrue(all(row[i] > 0 for i, row in enumerate(case.tangent)))
            self.assertLess(energy(case.tangent, case.modes.witness), 0)
            self.assertEqual(energy(case.tangent, (1, -2, 2, -1)),
                             Q(-12920477999104, 464080276125))
        # An all-loaded chain also admits this direction at greater thrust.
        self.assertLess(energy(evaluate(s, (1, 1, 1, 1)).tangent, (1, -2, 2, -1)), 0)

    def test_only_odd_span_escapes(self):
        s = Slab(span=Q("7.4"), rise=Q("0.27"), shell=Q("0.075"), dead=21, live=20,
                 bending=4568, axial=7768200, tie=800000, column=120000)
        report = certify(s)
        self.assertTrue(report.single.safe)
        self.assertEqual(report.failed_spans, (3,))
        self.assertEqual([c.pattern for c in report.alternating if c.escapes], [(0, 1, 0)])
        self.assertTrue(certify(replace(s, live=0, column=0)).safe)

    def test_invalid_inputs(self):
        for value in (True, -1, 0, 0.1, float("nan"), "9"):
            with self.assertRaises(ValueError):
                Slab(span=value)
        for pattern in ((), (0, 0, 0, 0, 0), (1, True), (1, 2)):
            with self.assertRaises(ValueError):
                evaluate(Slab(), pattern)
        for matrix in ((), ((0, 1),), ((1, 0), (1, 1)), ((1.0,),)):
            with self.assertRaises(ValueError):
                inertia(matrix)
        with self.assertRaisesRegex(ValueError, "slack tie"):
            certify(Slab(prestress=1))

    def test_no_optimized_away_guards(self):
        for path in ROOT.glob("*.py"):
            tree = ast.parse(path.read_text(encoding="utf-8"))
            self.assertFalse(any(isinstance(node, ast.Assert) for node in ast.walk(tree)), path)


if __name__ == "__main__":
    unittest.main()
