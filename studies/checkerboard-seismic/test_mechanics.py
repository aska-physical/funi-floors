"""Boundary, dimensional and independent equation checks on the model."""

import ast
from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from arch import G, arch, section
from certify import certificate, verify
from connections import connections, pin_forces
from seismic import CASES, DRIFT, FLOOR, reinforcement, seismic
from tied import tied


class Mechanics(unittest.TestCase):
    def test_continuous_cuts(self):
        for left, right in ((0, 0), (15, 15), (15, 0), (0, 15), (Q(1, 7), Q(3, 2))):
            for j in range(65):
                x = Q(9*j, 64)
                a, b, h, m, e = section(x, left, right)
                u = min(x, 9-x)
                sign = 1 if x <= Q(9, 2) else -1
                self.assertEqual(m, sign*3*(left-right)*u*(9-2*u)/8)
                self.assertEqual(h*e, m)
                self.assertEqual((b, a, h, m, e), section(9-x, right, left))

    def test_thresholds(self):
        data = arch()
        self.assertEqual(data["half_M1_kNm"], Q(3645, 64))
        self.assertEqual(data["half_e1_mm"], 1000*Q(285, 5552))
        for name, witness in (("shell", 1), ("rib", 3), ("shell_edge", 4), ("rib_edge", 25),
                              ("t_bottom", 1), ("t_top", 2)):
            first = data[name+"_first_kPa"]
            k = data[name+"_limit_mm"]
            root = G*data[name+"_critical_q_over_g"]
            self.assertEqual(first, witness)
            self.assertEqual(1000*section(Q(9, 4), root, 0)[4], k)
            for q in range(first+1):
                self.assertEqual(section(Q(9, 4), q, q)[4], 0)
                self.assertEqual(1000*section(Q(9, 4), q, 0)[4] > k, q == first)
            if data[name+"_ok"] == 0:
                lo, hi = data[name+"_onset_lo_mm"], data[name+"_onset_hi_mm"]
                self.assertEqual(hi-lo, Q(1, 10**6))
                self.assertLess(1000*section(lo/1000, 15, 0)[4], k)
                self.assertGreaterEqual(1000*section(hi/1000, 15, 0)[4], k)
        self.assertEqual(data["shell_critical_q_over_g"], Q(44, 149))
        self.assertEqual(data["rib_critical_q_over_g"], Q(92, 125))
        self.assertEqual(data["compression_first_kPa"], 6)
        for q in (5, 6, G*data["compression_critical_q_over_g"]):
            _, _, h, m, _ = section(Q(27, 4), q, 0)
            stress = 1000*h/data["area_mm2"] - 10**6*m*(115-data["centroid_mm"])/data["inertia_mm4"]
            self.assertEqual(stress > Q(45, 2), q == 6)
            self.assertEqual(stress == Q(45, 2), q not in (5, 6))

    def test_seams(self):
        data = arch()
        self.assertEqual(data["key_reference_kN"], Q(405, 8))
        self.assertEqual(data["three_residual_e_mm"], 1000*section(Q(9, 4), 10, 5)[4])
        self.assertGreater(data["three_residual_e_mm"], data["t_top_limit_mm"])
        self.assertEqual(data["pair_full_residual_e_mm"], 0)
        for case, divisor, first in (("pair_half", 8, 14), ("pair_full", 4, 7), ("three", 6, 10)):
            self.assertEqual(data[case+"_first_kPa"], first)
            self.assertLessEqual(Q((first-1)*27, divisor), 44)
            self.assertGreater(Q(first*27, divisor), 44)
            for suffix, factor in (("", 1), ("_uls", Q(8, 5))):
                n = data[case+"_min_keys"+suffix]
                load = data[case+"_force_kN"]*factor
                self.assertLess((n-1)*44, load)
                self.assertGreaterEqual(n*44, load)
        for q in (7, 8, G*data["pair_joint_critical_q_over_g"]):
            shift = Q(44*2, 9*3)
            residual = section(Q(9, 4), q-shift, shift)[4]
            self.assertEqual(1000*residual > data["t_bottom_limit_mm"], q == 8)
            self.assertEqual(1000*residual == data["t_bottom_limit_mm"], q not in (7, 8))

    def test_web_and_pin_loads(self):
        data = connections()
        self.assertEqual(data["web_leg_kN2"]*32, data["web_full_kN"]**2)
        self.assertEqual(data["web_min_area_mm2"], 50)
        self.assertEqual(data["web_min_area_legs_only_mm2"], 56)
        self.assertEqual(data["web_local_fit"], 0)
        for weights in ((1,), (1, 1, 1), (1, 4, 1), (1, 3, 2, 6), (1,)*5):
            p = pin_forces(weights, 700)
            self.assertEqual(sum(p), 700)
            self.assertEqual(p[::-1], pin_forces(weights[::-1], 700))
        self.assertEqual(pin_forces((1, 4, 1), 700), (245, 105, 105, 245))
        self.assertEqual(data["end_uniform_nominal_peak_kN"], 275)
        self.assertLess(data["end_reported_kN"], data["end_graded_limit_kN"])
        self.assertGreater(data["end_rigid_kN"], data["end_graded_limit_kN"])

    def test_force_brackets(self):
        data = connections()
        for name, square in (("web_leg_kN", data["web_leg_kN2"]),
                             ("web_concrete_kN", data["web_concrete_kN2"]),
                             ("web_braced_kN", data["web_braced_kN2"]),
                             ("end_single_component_kN", data["end_rigid_kN"]**2/2),
                             ("end_single_bearing_MPa", data["end_single_bearing_MPa2"]),
                             ("end_single_limit_kN", 2*260**2)):
            lo, hi = data[name+"_lo"], data[name+"_hi"]
            self.assertEqual(hi-lo, Q(1, 1000))
            self.assertLess(lo*lo, square)
            self.assertGreater(hi*hi, square)

    def test_compatible_bounds(self):
        data = tied()
        term = total = Q(1)
        for n in range(1, 51):
            term *= Q(125, 29*n)
            total += term
        self.assertLess(data["tied_exp_lo"], total)
        self.assertGreater(data["tied_exp_hi"], total + term)
        self.assertLess(data["tied_sqrt50_lo"]**2, 50)
        self.assertGreater(data["tied_sqrt50_hi"]**2, 50)
        self.assertGreater(data["tied_left_e_mm_lo"], Q(115, 6))
        self.assertLess(data["tied_right_e_mm_hi"], -Q(115, 6))
        self.assertLess(data["tied_full_uls_rib_kN_hi"], 720)

    def test_drift_boundary(self):
        delta = Q(1, 10**16)
        self.assertFalse(reinforcement(FLOOR, 1))
        self.assertTrue(reinforcement(FLOOR+delta, 1))
        self.assertFalse(reinforcement(DRIFT, (Q(3, 10)-delta)**2))
        self.assertTrue(reinforcement(DRIFT, Q(9, 100)))
        self.assertTrue(reinforcement(DRIFT, (Q(3, 10)+delta)**2))
        self.assertTrue(reinforcement(Q(7, 200), 0))
        for k in CASES:
            s = seismic(k)
            self.assertEqual(s["eccentric_first"], int(k == 200000))
            self.assertEqual(s["eccentric_ok"], int(k == 20000))
            self.assertEqual(s["reinforcement_required"], 1)
            self.assertLess(s["ratio_lo"]**2, s["gravity_ratio_sq"])
            self.assertGreater(s["ratio_hi"]**2, s["gravity_ratio_sq"])
            for side in ("lo", "hi"):
                upper = side == "hi"
                live = s["trigger_q_"+side+"_kPa"]
                stress = (Q(7, 5)*G+live)*s["tributary_m2"]*1000/(3340*335)
                self.assertEqual(reinforcement(DRIFT, stress**2/s["phi_vc_MPa2"]), upper)
                for m in (k*s["ecc_drift_"+side], FLOOR*s["switch_K_"+side],
                          s["collector_drift"]*s["strength_switch_K_"+side]):
                    surplus = s["vg_MPa"] + Q(2, 5)*m*10**6*Q(835, 2)/s["Jc_mm4"] - s["collar_offset_MPa"]
                    self.assertGreater(surplus, 0)
                    self.assertEqual(surplus**2 > s["collar_radical_MPa2"], upper)
            self.assertEqual(s["collector_kN"]*2, s["lateral_kN"])
            self.assertEqual(s["chord_kN"]*9, s["diaphragm_M_kNm"])
            self.assertEqual(s["chord_flow_kN_per_m"]*9, s["collector_kN"])

    def test_pi_enclosure(self):
        def series(n, count):
            return sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(count))

        self.assertLess(Q(103993, 33102), 16*series(5, 8) - 4*series(239, 9))
        self.assertGreater(Q(104348, 33215), 16*series(5, 9) - 4*series(239, 8))

    def test_reject_invalid_inputs(self):
        for bad in (False, None, "1", -1, object()):
            for fn, args in ((section, (bad, 1, 0)), (section, (1, bad, 0)),
                             (reinforcement, (bad, 1)), (seismic, (bad,)),
                             (pin_forces, ((1, 2), bad)), (verify, (bad,))):
                with self.assertRaises(ValueError):
                    fn(*args)
        for weights in ((), (0, 1), (True,), (Q(1),), [1, 1]):
            with self.assertRaises(ValueError):
                pin_forces(weights, 1)
        with self.assertRaises(ValueError):
            section(10, 1, 1)
        for k in CASES:
            raw = certificate(k)
            self.assertLessEqual(len(raw), 32768)
            self.assertEqual(raw, (HERE/f"case-{k}.json").read_bytes())
            verify(raw)

    def test_source_guards(self):
        root = HERE.parent.parent
        sources = [*root.glob("*.py"), *root.glob("tests/*.py"), *root.glob("studies/*/*.py")]
        for path in sources:
            tree = ast.parse(path.read_bytes())
            self.assertFalse(any(isinstance(n, ast.Assert) for n in ast.walk(tree)), path)
            if path.parent == HERE:
                for node in ast.walk(tree):
                    if isinstance(node, ast.Constant):
                        self.assertNotIsInstance(node.value, (float, complex))
                    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                        self.assertNotIn(node.func.id, ("float", "complex", "eval", "exec"))


if __name__ == "__main__":
    unittest.main()
