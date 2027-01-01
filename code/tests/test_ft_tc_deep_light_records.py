"""Audit checked-in worker results without repeating 122880-state traces."""
import hashlib
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"code/src"))
import ft_tc_deep_light as light
import ft_tc_deep_light_joint as joint
import ft_tc_deep_light_order as order

RUN = ROOT/"results/runs/2027-01-01-ft-tc-deep"


def read(name):
    return json.loads((RUN/name).read_bytes())


class RecordTests(unittest.TestCase):
    def test_small_ring_replay(self):
        replay = read("light_replay.json")
        self.assertEqual(replay["driver"], "evr")
        self.assertTrue(replay["passed"])
        self.assertEqual(len(replay["rows"]), 16)
        for r in replay["rows"]:
            self.assertEqual(r["levels"], 30)
            self.assertEqual(r["temperature_count"], 57)
            self.assertLess(r["max_absolute_readout"], 1e-12)
            self.assertLess(r["relative_slopes"], 1e-9)
            self.assertLess(r["relative_orders_1_3_5"], 1e-9)
            if r["delta"] == "0.4001":
                self.assertLess(r["distance_previous_marginal"], 1e-12)

    def test_worker_and_postprocessing(self):
        records = {}
        combined, ranked = read("light_joint12.json"), read("light_order12.json")
        self.assertEqual(len(combined["rows"]), 4)
        self.assertEqual(len(ranked["rows"]), 2)
        for delta in light.CASES:
            for name, params in light.CASES[delta].items():
                suffix = delta.split(".")[1]+"-"+name
                path = RUN/"worker"/suffix/("light12-"+suffix+".json")
                sha = hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
                for data in (combined, ranked):
                    self.assertEqual(data["hashes"][path.relative_to(ROOT).as_posix()], sha)
                worker = json.loads(path.read_bytes())
                self.assertTrue(worker["passed"])
                self.assertEqual(worker["solver"], "evr")
                self.assertIsNone(worker["seed"])
                self.assertEqual(len(worker["hashes"]), 5)
                r, = worker["rows"]
                self.assertEqual(r["N"], 12)
                self.assertEqual((r["delta"], r["station"]), (delta, name))
                self.assertEqual(tuple(r[key] for key in ("g", "T", "P", "Q")), params)
                self.assertLess(r["compare"]["max_trace_distance"], 2e-8)
                self.assertLess(r["compare"]["max_relative_orders_1_3_5"], 2e-9)
                for size, key in ((24, "coarse"), (30, "fine")):
                    self.assertEqual(r[key]["eigenstates"], size*(1 << 12))
                    self.assertEqual(r[key]["center_peaks"], [0.])
                f = r["fine"]
                for w in (f["windows"][0], f["windows"][-1]):
                    np.testing.assert_allclose(w["delta"], w["decimal48"], rtol=1e-9, atol=0)
                entry = next(v for v in combined["rows"] if (v["delta"], v["station"]) == (delta, name))
                compare = joint.joint(r)
                np.testing.assert_allclose(entry["observed_scaled_ratios"]["U_Z"],
                                           compare["observed_scaled_ratios"]["U_Z"])
                self.assertGreater(entry["fine"]["min_scaled_ratios"]["U_Z"], 17.)
                records[delta, name] = r
            result = order.order_row(records[delta, "P"], records[delta, "Q"])
            expected = next(z for z in ranked["rows"] if z["delta"] == delta)
            self.assertTrue(all(expected["fine"]["agrees_with_targets"]))
            np.testing.assert_allclose(result["fine"]["relative_deviation"],
                                       expected["fine"]["relative_deviation"])
            self.assertLess(max(expected["fine"]["relative_deviation"]), .004)
            for w in expected["contrasts"]:
                self.assertTrue(all(x > 0 for x in w["signed_over_target"][0]))
                self.assertLess(w["signed_over_target"][1][2], 0.)


if __name__ == "__main__":
    unittest.main()
