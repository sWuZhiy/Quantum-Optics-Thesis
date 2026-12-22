"""Regression guards for replaying the fixed-temperature onset tests."""
import copy
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_isotherm import PRIOR, BATCH, assess, precision_replay, read, signed_test


class IsothermTests(unittest.TestCase):
    def test_sign_and_resolution(self):
        d = dict(resolved=True, values={"main":-2e-10}, resolution=1e-11)
        self.assertTrue(signed_test(d,-1,[-2.01e-10]))
        self.assertFalse(signed_test(d,1,[]))
        self.assertFalse(signed_test(d,-1,[-2.2e-10]))
        self.assertFalse(signed_test(dict(d,resolved=False),-1,[]))

    def test_decimal_fixed_m_replay(self):
        p = read(PRIOR/"precision.json")["cases"][0]
        r = copy.deepcopy(p["results"][0])
        values = precision_replay(r,float(p["center"]),p["f0"])
        self.assertLess(max(map(abs,values)),1e-12)
        r["values"]["9"]["f"] = "0"
        with self.assertRaises(ValueError):
            precision_replay(r,float(p["center"]),p["f0"])

    def test_finite_jump_and_veto(self):
        cfg = read(PRIOR/"run/status.json")["config"]
        t = read(PRIOR/"run/T0.255000.json")
        prec = read(PRIOR/"precision.json")["cases"][0]
        v = assess(t,cfg,cfg["cases"][0],prec)
        self.assertEqual(v["order"],"first")
        self.assertAlmostEqual(v["jump"],.0539677,places=6)
        self.assertIsNone(v["probes"][1]["ratio"])
        rec = t["scans"]["coarse"]["fixed_g"][0]
        rec["best"] = dict(rec["best"], value=-1e-7)
        self.assertEqual(assess(t,cfg,cfg["cases"][0],prec)["order"],"unresolved")

    def test_stationary_far_field_veto(self):
        cfg = read(BATCH/"D030/run/status.json")["config"]
        t = read(BATCH/"D030/run/T0.255000.json")
        prec = read(BATCH/"D030/precision.json")["cases"][0]
        self.assertEqual(assess(t,cfg,cfg["cases"][0],prec)["order"],"continuous")
        t["scans"]["alternative"]["onset"] -= 1e-7
        self.assertEqual(assess(t,cfg,cfg["cases"][0],prec)["order"],"unresolved")


if __name__ == "__main__":
    unittest.main()
