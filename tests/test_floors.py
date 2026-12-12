"""Exercise the isolated command line including hold and invalid-input exits."""

import json
from pathlib import Path
import subprocess
import sys
import unittest

CLI = Path(__file__).resolve().parents[1] / "floors.py"


class TestRequests(unittest.TestCase):
    def run_cli(self, action, payload, status):
        flags = ["-I", "-B", "-W", "error"]
        if sys.flags.optimize:
            flags.append("-O")
        run = subprocess.run([sys.executable, *flags, str(CLI), action],
                             input=payload, text=True, capture_output=True)
        self.assertEqual(run.returncode, status, run.stderr)
        if status == 2:
            self.assertFalse(run.stdout)
            return None
        return json.loads(run.stdout)

    def test_witnesses_and_plan(self):
        slab = self.run_cli("slab", '{"rise":"153/1000","dead":27,"live":2,'
                             '"tie":900000,"column":100000}', 1)
        self.assertEqual(slab["failed_spans"], [4])
        self.assertEqual(slab["alternating"][-1]["modes"]["inertia"], [3, 0, 1])
        shop = self.run_cli("order", '{"spec":{"span":5998,"shell":55,"spacing":120,'
                            '"kerf":4},"tolerance":{"kerf":1}}', 1)
        self.assertEqual([b["cost"] for b in shop["orders"]], [19000, 20520])
        plan = self.run_cli("stock", '{"pieces":[5998,5998],"kerf":4}', 0)
        self.assertEqual(plan["bars"], [[12000, [5998, 5998]]])

    def test_invalid_requests(self):
        for bad in ('{"rise":0.153}', '{"rise":"1/0"}', '{"live":0,"live":20}', '{"span":true}'):
            self.run_cli("slab", bad, 2)
        self.run_cli("order", '{"spec":{}}', 2)


if __name__ == "__main__":
    unittest.main()
