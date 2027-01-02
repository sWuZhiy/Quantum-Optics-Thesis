"""Independent checks of the optical return between global peak temperatures."""
import json
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"code/src"))
from ft_tc_excess_across import BASE, baseline, box


class OpticalReturn(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.z = json.loads((BASE/"zero/zero.json").read_bytes())
        cls.data = json.loads((BASE/"near/across.json").read_bytes())

    def test_baseline_at_anchors(self):
        for v in self.z["rows"]:
            if F(v["delta"][0]) >= F(".395"):
                estimate = baseline(self.z, box(v["delta"]))
                self.assertFalse((estimate-box(v["P0"])).sign())

    def test_bracket(self):
        last = F(".395")
        for r in self.data["rows"]:
            a, b = map(F, r["delta"])
            self.assertEqual(a, last)
            self.assertGreater(b, a)
            last = b
            self.assertEqual(baseline(self.z,box(r["delta"])).pair(), r["P0"])
            self.assertGreater(F(r["at136"][0]), 0)
            self.assertLess(F(r["at142"][1]), 0)
            l, h = map(F, r["Tzero"])
            self.assertTrue(F(".136") < l <= h < F(".142"))
        self.assertEqual(last, F(".398"))

    def test_all_later_sections(self):
        for r in self.data["rows"]:
            last = F(".136")
            for v in r["cells"]:
                a, b = map(F, v["T"])
                self.assertEqual(last, a)
                self.assertLess(a, b)
                if "below" in v:
                    self.assertGreaterEqual(a, F(".142"))
                    self.assertLess(F(v["below"]), 0)
                else:
                    self.assertLess(F(v["Pt"][1]), 0)
                last = b
            self.assertEqual(last, F(".166") if F(r["delta"][1])<=F(".3975") else F(".15"))
