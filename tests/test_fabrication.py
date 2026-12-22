"""Purchase decisions at exact steel, shear and stock thresholds."""

import sys
import unittest
from dataclasses import replace
from fractions import Fraction
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from fabrication import BOM, Spec, Tolerance, _rail_count, demand, detect, order


class FabricationTests(unittest.TestCase):
    def check_pair(self, spec, tolerance):
        decision = detect(spec, tolerance)
        self.assertEqual(decision.status, "HOLD_AMBIGUOUS")
        self.assertIsNone(decision.bom)
        a, b = decision.witness
        distance = 0
        for axis, radius in vars(tolerance).items():
            for point in (a, b):
                self.assertEqual(point.live, spec.live)
                self.assertLessEqual(abs(getattr(point, axis) - getattr(spec, axis)), radius)
            distance += abs(getattr(a, axis) - getattr(b, axis))
        self.assertEqual(distance, 1)
        self.assertNotEqual(order(a), order(b))
        return order(a), order(b)

    def test_square_column_pattern(self):
        spec = Spec(9000, 55, 120, 3)
        thrust, shear = demand(spec)
        self.assertEqual(thrust, Fraction(55671300, 19))
        # ACI 318-14 §8.10.7.2 gives 546.21 kN m and γv = 0.4 on the square.
        direct = Fraction("27.492") * (81 - Fraction("0.835")**2) * 1000 / (3340 * 335)
        jc = Fraction(335 * 835**3 + 835 * 335**3, 6) + Fraction(335 * 835**3, 2)
        self.assertEqual(shear, direct + Fraction(2, 5) * 546210000 * 835 / (2 * jc))
        self.assertEqual(order(spec), BOM(32, 10, 16, (0, 10), (1, 1), 90140))

    def test_tie_ceiling_and_diameter(self):
        spec = Spec(3040, 30, 120, 3, 21705)
        self.assertEqual(demand(spec)[0], 3 * 380 * 400)
        self.assertEqual(order(spec).ties, 3)
        self.assertEqual(order(replace(spec, live=21706)).ties, 4)
        a, b = self.check_pair(Spec(7101, 55, 120, 3), Tolerance(shell=3))
        self.assertEqual((a.tie_mm, a.ties, b.tie_mm, b.ties), (22, 12, 25, 10))

    def test_rail_change_at_constant_invoice(self):
        a, b = self.check_pair(Spec(8350, 55, 120, 3), Tolerance(spacing=2))
        self.assertEqual((a.rails, b.rails), (12, 16))
        self.assertEqual(a.cost, b.cost)
        a, b = self.check_pair(Spec(7250, 55, 120, 3), Tolerance(shell=3))
        self.assertEqual((a.rails, b.rails), (8, 0))

    def test_shear_equality_without_rounding(self):
        # d = 390 makes λs sqrt(50) exactly 25/4 MPa.
        tiny = Fraction(1, 10**50)
        plain = Fraction(3, 4) * Fraction(33, 100) * Fraction(25, 4)
        steel = Fraction(8 * 2 * 78 * 400, 4 * 890 * 120)
        reinforced = Fraction(3, 4) * (Fraction(17, 100) * Fraction(25, 4) + steel)
        self.assertEqual(_rail_count(390, 120, plain), 0)
        self.assertEqual(_rail_count(390, 120, plain + tiny), 8)
        self.assertEqual(_rail_count(390, 120, reinforced), 8)
        self.assertEqual(_rail_count(390, 120, reinforced + tiny), 12)

    def test_both_stock_types_at_positive_kerf(self):
        # 2 × 5998 + 4 = 12000 exactly.
        a, b = self.check_pair(Spec(5998, 55, 120, 4), Tolerance(kerf=1))
        self.assertEqual((a.tie_stock, b.tie_stock), ((1, 4), (9, 0)))
        self.assertEqual((a.cost, b.cost), (19000, 20520))
        a, b = self.check_pair(Spec(7800, 54, 120, 3), Tolerance(kerf=1))
        self.assertEqual((a.rail_stock, b.rail_stock), ((0, 1), (1, 1)))
        self.check_pair(Spec(6000, 55, 120, 3), Tolerance(span=5))

    def test_opposite_corners_can_hide_rail_change(self):
        low = Spec(8524, 60, 104, 2, 12242)
        high = Spec(8532, 66, 110, 4, 12242)
        self.assertEqual(order(low), order(high))
        a, b = self.check_pair(Spec(8528, 63, 107, 3, 12242), Tolerance(4, 3, 3, 1))
        self.assertNotEqual(a.rails, b.rails)

    def test_grid_and_singleton(self):
        for spec in (Spec(8600, 55, 120, 3), Spec(7800, 55, 120, 3)):
            self.assertEqual(detect(spec, Tolerance()).bom, order(spec))
            grid = {order(Spec(spec.span + l, 55 + t, 120 + s, 3 + k))
                    for l, t, s, k in product((-1, 0, 1), repeat=4)}
            tolerance = Tolerance(1, 1, 1, 1)
            if len(grid) == 1:
                decision = detect(spec, tolerance)
                self.assertEqual(decision.status, "CERTIFIED_INVARIANT")
                self.assertEqual(decision.bom, order(spec))
                self.assertIsNone(decision.witness)
            else:
                self.check_pair(spec, tolerance)

    def test_invalid_domain_cannot_release(self):
        spec = Spec(9000, 55, 120, 3)
        for value in (True, -1, 1.0, float("nan"), Fraction(1, 2)):
            with self.assertRaises(ValueError):
                replace(spec, kerf=value)
            with self.assertRaises(ValueError):
                Tolerance(shell=value)
        with self.assertRaisesRegex(ValueError, "punching stress cap"):
            detect(spec, Tolerance(shell=3))
        with self.assertRaisesRegex(ValueError, "pitch"):
            detect(replace(spec, span=7000, spacing=167), Tolerance(shell=2, spacing=1))
        with self.assertRaisesRegex(ValueError, "tie demand"):
            order(replace(spec, span=12000, live=30000))
        with self.assertRaises(ValueError):
            detect(spec, Tolerance(kerf=4))


if __name__ == "__main__":
    unittest.main()
