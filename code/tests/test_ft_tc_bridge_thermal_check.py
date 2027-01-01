"""Tests for fixed-g heating diagnostics from independent ring residues."""
from decimal import Decimal as D, localcontext
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_bridge_thermal_check import SPANS, central4, crossing, trial


class BridgeThermal(unittest.TestCase):
    def test_derivative_is_exact_for_quartics(self):
        f = lambda x: 3*x**4-7*x**3+2*x**2-x+1
        t = D(".4")
        self.assertEqual(central4(f, t, D(".01")), 12*t**3-21*t*t+4*t-1)

    def test_two_opposite_crossings(self):
        data = trial(D(".40024"), 90, "1e-9")
        entry, exit_ = data["crossings"]
        self.assertLess(abs(entry["T"]-D(".11662076")), D("1e-8"))
        self.assertLess(abs(exit_["T"]-D(".36385215")), D("1e-8"))
        self.assertLess(entry["dg_local_dT"], 0)
        self.assertGreater(exit_["dg_local_dT"], 0)
        self.assertGreater(entry["conditional_phi_squared_slope_abs"],
                           exit_["conditional_phi_squared_slope_abs"])
        self.assertEqual([row["r"] < 0 for row in data["probes"]], [False, True, False])

    def test_preempted_local_crossing_has_no_continuous_slope(self):
        with localcontext() as ctx:
            ctx.prec = 90
            row = crossing(D(".40024"), D(".54773"), SPANS[0], D("1e-9"))
            self.assertLess(row["a4"], 0)
            self.assertNotIn("conditional_phi_squared_slope_abs", row)


if __name__ == "__main__":
    unittest.main()
