"""Cross-check exact plans against item-by-item assignment to labeled stock sizes."""

import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import stock


def brute_score(order, kerf, prices):
    # Each state records (stock size, remaining room) for each open bar.
    states = {()}
    for cut in order:
        next_states = set()
        for bars in states:
            for size in (6000, 12000):
                if cut <= size:
                    next_states.add(tuple(sorted(bars + ((size, size - cut),))))
            for i, (size, room) in enumerate(bars):
                if cut + kerf <= room:
                    updated = bars[:i] + ((size, room - cut - kerf),) + bars[i + 1:]
                    next_states.add(tuple(sorted(updated)))
        states = next_states
    costs = dict(zip((6000, 12000), prices))
    return min((sum(costs[x] for x, _ in bars), sum(x for x, _ in bars), len(bars))
               for bars in states)


class TestStock(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        library = Path(tmp.name) / "stock.so"
        subprocess.run(["cc", "-std=c11", "-O3", "-Wall", "-Wextra", "-Werror", "-fPIC",
                        "-shared", str(ROOT / "stock.c"), "-o", str(library)], check=True)
        cls.native = stock.Native(library)

    def check(self, order, kerf, prices=(600, 1100)):
        plan = stock.optimize(iter(order), kerf, prices)
        self.assertEqual(plan, self.native.optimize(reversed(order), kerf, prices))
        self.assertCountEqual(order, [x for _, cuts in plan.bars for x in cuts])
        for size, cuts in plan.bars:
            self.assertIn(size, (6000, 12000))
            self.assertTrue(cuts)
            self.assertLessEqual(sum(cuts) + kerf * (len(cuts) - 1), size)
        self.assertEqual(plan.cost, sum(p * n for p, n in zip(prices, plan.counts)))
        score = plan.cost, sum(size for size, _ in plan.bars), len(plan.bars)
        self.assertEqual(score, brute_score(order, kerf, prices))
        return plan.counts

    def test_boundaries_and_tie_breaks(self):
        self.assertEqual(self.check([], 0), (0, 0))
        self.assertEqual(self.check([12000], 5), (0, 1))
        self.assertEqual(self.check([2999, 2999], 2), (1, 0))
        self.assertEqual(self.check([2999, 2999], 3), (0, 1))
        self.assertEqual(self.check([5999, 5999], 3), (2, 0))
        self.assertEqual(self.check([5999, 5999], 2, (600, 1200)), (0, 1))
        self.assertEqual(self.check([4999], 4, (600, 600)), (1, 0))
        self.assertEqual(self.check([4999], 4, (600, 599)), (0, 1))
        # First fit decreasing would open a third bar.
        self.assertEqual(self.check([7198, 5998, 3598, 2398, 2398, 2398], 2), (0, 2))
        self.assertEqual(self.check([7198, 5998], 2), (1, 1))

    def test_independent_assignments(self):
        rng = random.Random(6000)
        for _ in range(80):
            order = rng.choices([400, 999, 1998, 2999, 3999, 5998, 8999, 12000], k=6)
            self.check(order, rng.randrange(6), (600, rng.randrange(500, 1600)))

    def test_bounds_before_narrowing(self):
        for solve in (stock.optimize, self.native.optimize):
            self.assertEqual(solve([12000] * 128, 12000, (1, 10**9)).cost, 128 * 10**9)
            for bad in (0, -1, 12001, 2**32 + 7, 3.0, True):
                with self.assertRaises(ValueError):
                    solve([bad], 2)
            for bad in (-1, 2**32 + 2, 12001, 2.0, True):
                with self.assertRaises(ValueError):
                    solve([1], bad)
            for bad in ((1,), (1, 2, 3), (0, 1), (True, 2), (1, 2**32 + 3)):
                with self.assertRaises(ValueError):
                    solve([1], 2, bad)
            for bad in ([1] * 129, range(1, 15)):
                with self.assertRaises(ValueError):
                    solve(bad, 2)


if __name__ == "__main__":
    unittest.main()
