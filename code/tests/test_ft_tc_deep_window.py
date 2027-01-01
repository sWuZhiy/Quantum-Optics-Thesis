"""Regression and gap checks for the low-temperature extension at Delta=0.40005."""
from copy import deepcopy
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))

import ft_tc_deep_window as w
import ft_tc_deep_window_nodes as nodes
from ft_tc_enclosure import I, ZERO
from ft_tc_open_trace import short_trace
from ft_tc_scale_field import point


class DeepWindowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = ROOT/"results/runs/2027-01-01-ft-tc-deep"
        cls.record = w.verified(folder/"window.json")
        cls.section, = cls.record["sections"]
        cls.grid = w.verified(folder/"window_nodes.json")

    def test_shifted_three_site_trace(self):
        # Direct comparison on a temperature where both exponential bounds hold.
        t = point(".10")
        old = short_trace(t,w.D,3,(-1,-1),nodes.DEGREE)
        shifted = nodes.down_trace(t).t
        for a,b in zip(shifted,old,strict=True):
            self.assertFalse((a-b).sign())
        # At the new cold edge count the five energy/multiplicity groups directly.
        t = point(".09")
        b,d = t.inv(),w.D
        # 0, 1, 2 adjacent, 2 separated and 3 up spins in down/down boundaries.
        energies = ((1,point("-.8")-2*d),(3,-d),(2,ZERO),(1,point(".8")),(1,d))
        exact = sum(m*(-b*e).exp() for m,e in energies)
        self.assertFalse((nodes.down_trace(t).t[0]-exact).sign())

    def test_replay_budgets_and_thermal_path(self):
        self.assertEqual(w.cold_bounds(),self.record["cold_bounds"])
        self.assertEqual(w.hot_bounds(),self.record["hot_bounds"])
        self.assertEqual(w.thermal(),self.section["plan"])
        self.assertEqual(w.thresholds(),{k:self.section[k] for k in (
            "delta","cut","g","T_minus","T_plus","F_brackets","g_lower","g_upper","width")})

    def test_unique_pair(self):
        f = [[I(*row[-1])] for row in self.grid["cold"]]
        fit = [a for a, in w.transform(f)]
        self.assertEqual(w.topology(fit),self.section["topology"])
        with self.assertRaises(ArithmeticError):
            w.topology([-q for q in fit])
        self.assertLess(w.box(self.section["T_minus"]).hi,point(".1").lo)
        self.assertGreater(w.box(self.section["width"]).lo,point("8.85e-5").hi)

    def test_continuous_coverage_and_failure_modes(self):
        fields = self.section["coverage"]
        self.assertEqual(w.audit(fields),self.section["summary"])
        damaged = deepcopy(fields)
        damaged[0]["fields"].pop(0)
        with self.assertRaises(ArithmeticError):
            w.audit(damaged)
        with self.assertRaises(ArithmeticError):
            w.audit(fields,point(".001"))
        hot = self.section["hot"]["cells"]
        w.hot.audit(hot)
        with self.assertRaises(ArithmeticError):
            w.hot.audit(hot[1:])


if __name__=="__main__":
    unittest.main()
