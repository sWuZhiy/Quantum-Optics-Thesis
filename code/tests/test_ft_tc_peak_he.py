"""Regression tests for the separate multilevel model in He (2026)."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))

from ft_tc_peak_he import Doublets, EXPECTED, analyse, free_ed


class HeControlTests(unittest.TestCase):
    def test_field_response_and_landau(self):
        for t in (.045, .057, .08, .095):
            m = Doublets(t)
            f0 = free_ed(0., t)[0]
            for x in (.03, .27, .75):
                rx, slope = m.values(x)
                self.assertAlmostEqual(x*rx, f0-free_ed(x, t)[0], places=13)
                h = 1e-6
                fd = (free_ed(x-h, t)[0]-free_ed(x+h, t)[0])/(2*h)
                self.assertAlmostEqual(slope, fd, places=8)
            # Negative of the two leading finite-field coefficients of R.
            h = .0001
            r1, r2, r3 = (m.values(k*h)[0] for k in (1, 2, 3))
            d = (18*r1-9*r2+2*r3-11*m.local)/(6*h)
            dd = (2*m.local-5*r1+4*r2-r3)/(h*h)
            self.assertAlmostEqual(m.c4, -d, delta=1e-7)
            self.assertAlmostEqual(m.c6, -dd/2, delta=1e-4)

    def test_coexistence_derivatives(self):
        for t in (.05, .068, .085):
            h = 1e-6
            a, b, c = (Doublets(u).row() for u in (t-h, t, t+h))
            for key, slope, p in (("phi", "dphi2_dT", 2), ("Q", "dQ_dT", 1),
                                  ("M", "M_T", 1), ("Q_over_phi2", "d_ratio_dT", 1)):
                self.assertAlmostEqual((c[key]**p-a[key]**p)/(2*h), b[slope],
                                       delta=1e-6)
            self.assertAlmostEqual(2*b["coupling"]*b["phi"], b["q"], places=13)

    def test_peak_order_and_external_values(self):
        rows = [analyse(n, m) for n, m in ((128, 32), (512, 128))]
        for z in rows:
            self.assertLess(max(map(abs, z["error_against_rounded_archive"].values())), 3e-8)
            self.assertAlmostEqual(z["heat_at_archived_jump70"], EXPECTED["heat70"], places=10)
            self.assertGreater(z["separation"], .015)
            self.assertGreater(z["heat_peak"]["Q"], z["endpoint"]["Q"])
            self.assertLess(z["derivative_ranges"]["dphi2_dT"][1], 0)
            self.assertGreater(z["derivative_ranges"]["d_ratio_dT"][0], 0)
            self.assertGreater(z["masked_quartic_zero"]["T"]-z["heat_peak"]["T"], .0003)
        self.assertAlmostEqual(rows[0]["separation"], rows[1]["separation"], places=10)

    def test_reject_noncoexisting_branch(self):
        with self.assertRaises(ArithmeticError):
            Doublets(.041).row()
        with self.assertRaises(ArithmeticError):
            Doublets(.12).row()


if __name__ == "__main__":
    unittest.main()
