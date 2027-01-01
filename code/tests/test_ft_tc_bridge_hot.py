"""Hot-strip error, coverage, and fixed-g tail checks."""
from fractions import Fraction as Rat
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
import ft_tc_bridge_hot as hot
from ft_tc_enclosure import ONE, ZERO
from ft_tc_global import P


class HotStripTests(unittest.TestCase):
    def test_analytic_and_tail(self):
        data = hot.bounds()
        ratio = Rat(hot.END)/(16*Rat(hot.G)**4)
        self.assertTrue(1 < Rat(data["tail_ratio_min"]) <= ratio)
        for err in data["errors"].values():
            self.assertTrue(0 < Rat(err["upper"]) < Rat(err["budget"]))
        for axis in data["axes"].values():
            self.assertLess(Rat(axis["small"]["F"]), hot.MF)
            self.assertLess(Rat(axis["large"]["det_over_x2"]), hot.MFIELD)

    def test_fail_if_assumptions_are_changed(self):
        for k, v in [("C", ".9"), ("Q", "1.6"), ("G", ".551"), ("NB", 16), ("ND", 2)]:
            with self.subTest(name=k), patch.object(hot, k, v):
                with self.assertRaises(ArithmeticError):
                    hot.bounds()

    def test_strict_schur_and_gap_detection(self):
        p = {name: P([ONE]) for name in hot.LABELS}
        fields = hot.cover_fields(p)
        cells = [dict(s=["-1","1"], F=".01", fields=fields)]
        hot.audit(cells)
        fields[0]["x"][0] = ".00001"
        with self.assertRaises(ArithmeticError):
            hot.audit(cells)
        fields[0]["x"][0] = "0"
        fields[0]["det"] = "0"
        with self.assertRaises(ArithmeticError):
            hot.audit(cells)
        p["det"] = P([ZERO, ONE])
        self.assertIsNone(hot.cover_fields(p))

    def test_det_uses_quartic_term(self):
        row = hot.node(0)
        self.assertEqual(len(row), 1+4*(hot.DEGREE+1)-2)
        self.assertGreater(row[0].lo, 0)
        self.assertGreater(row[1+3*(hot.DEGREE+1)].lo, 0)


if __name__ == "__main__":
    unittest.main()
