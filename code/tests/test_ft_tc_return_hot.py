"""Numerical and coverage checks on the short high-temperature extension."""
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/src"))
import ft_tc_return_hot as hot
from ft_tc_bridge_thermal import response
from ft_tc_enclosure import quartic_box


class HotConnection(unittest.TestCase):
    def test_linear_and_quartic(self):
        # Completely different formulas, one- and two-flip transfer probabilities.
        b, d = hot.B, hot.D
        a = hot.trace_pair(b, d)
        self.assertFalse((a[0] + response(b.inv(), d).v).sign())
        self.assertFalse((a[1] - quartic_box(b.inv(), d).v).sign())
        # Bound the propagated width in R throughout the small-field region.
        width = sum(F(v.hi-v.lo, hot.S)*F(".017")**i for i, v in enumerate(a[:6]))
        self.assertLess(width, F("1e-23"))

    def test_dct_mode_and_derivative(self):
        # T_3(s) = 4 s^3 - 3 s in the unprimed Chebyshev convention.
        x = hot.pt("-.37")
        for n in (hot.ND, hot.NB):
            row = hot.coefficients([4*u*u*u-3*u for u in hot.roots(n)])
            for i, a in enumerate(row):
                self.assertFalse((a-int(i==3)).sign())
            v = hot.dot(hot.derivative(row), hot.weights(x)[:n])
            self.assertFalse((v-(12*x*x-3)).sign())

    def test_continuous_coverage_and_comparison(self):
        case = ROOT / "results/runs/2027-01-02-ft-tc-return/hot/hot.json"
        data = hot.verified(case)
        self.assertTrue(data["passed"])
        self.assertEqual(data["disks"], hot.budget())
        self.assertEqual(len(data["rows"]), 200)
        hot.contiguous(data["rows"], "delta", hot.DOMAIN.lo, hot.DOMAIN.hi)
        for row in data["rows"]:
            self.assertLess(F(row["P_max"]), F(row["P0_min"]))
            self.assertLess(F(row["abs_Q_max"]), F(".0000172"))
            hot.contiguous(row["cells"], "T", hot.RANGE.lo, hot.RANGE.hi)
            for cell in row["cells"]:
                self.assertLess(F(cell["slope_max"]), 0)
                self.assertLess(F(cell["Rxx"][1]), 0)
                self.assertGreater(F(cell["ring_margin"]), 0)
                self.assertLessEqual(F(cell["P_max"]), F(row["P_max"]))
                self.assertLessEqual(F(cell["abs_Q_max"]), F(row["abs_Q_max"]))


if __name__ == "__main__":
    unittest.main()
