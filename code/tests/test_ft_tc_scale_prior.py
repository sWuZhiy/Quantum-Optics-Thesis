"""Reconstructed Gammelmark-Mølmer temperature paths, not FT-TC coefficients."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_scale_prior import Cut, CASES


class PriorTests(unittest.TestCase):
    def test_energy_and_derivatives(self):
        c = Cut(.30, .302, 128, 128)
        t, u, e = .60, .86, 1e-5
        self.assertAlmostEqual(c.potential(0,t), -t*np.logaddexp(1/t,-1/t), 14)
        self.assertAlmostEqual(c.slope(u,t),
                               (c.potential(u+e,t)-c.potential(u-e,t))/(2*e), 8)
        self.assertAlmostEqual(c.curvature(u,t),
                               (c.slope(u+e,t)-c.slope(u-e,t))/(2*e), 8)
        self.assertAlmostEqual(c.entropy(u,t),
                               (c.potential(u,t-e)-c.potential(u,t+e))/(2*e), 8)
        self.assertTrue(np.allclose(c.slope(c.grid[:,None],t),
                                    [c.slope(y,t) for y in c.grid], rtol=1e-13))

    def test_first_order_branches(self):
        _, h, w, low, high, order = CASES[0]
        c = Cut(h,w,128,128)
        a = c.crossing(low,1,True)
        b = c.crossing(high,order,False)
        self.assertAlmostEqual(a["t"], .3954380843, 8)
        self.assertAlmostEqual(b["t"], .6796744995, 8)
        for z in [a,b]:
            self.assertEqual(len(z["candidates"]), 3)
            self.assertGreater(z["jump"], .9)
            self.assertLess(z["candidates"][1]["F_uu"], 0)
            self.assertGreater(z["candidates"][1]["difference"], 0)
            self.assertGreater(z["absorbed_heat"], .003)

    def test_first_order_then_continuous(self):
        _, h, w, low, high, order = CASES[1]
        c = Cut(h,w,128,128)
        self.assertAlmostEqual(c.crossing(low,1,True)["t"], .2464778608, 8)
        b = c.crossing(high,order,False)
        self.assertAlmostEqual(b["t"], .8912954262, 8)
        self.assertEqual(b["jump"], 0)
        self.assertEqual(b["absorbed_heat"], 0)
        with self.assertRaises(ArithmeticError):
            c.crossing((.71,.8),2,True)  # local loss while already superradiant


if __name__ == "__main__":
    unittest.main()
