"""Numerical and analytic checks of the tuned crossover on a sextic test model."""
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"code"/"src"))

from ft_tc_scaleup_dyn_tangent import FOLD, contrast, crossing, parameters, polynomial
from ft_tc_upper_join import verified


class Tangent(unittest.TestCase):
    def test_best_symmetric_window(self):
        best = minimize_scalar(crossing, method="bounded", bounds=(1.e-4,.04999),
                               options={"xatol":1.e-11})
        self.assertTrue(best.success)
        self.assertAlmostEqual(best.x,.04234202,places=7)
        self.assertAlmostEqual(best.fun,131.38740990,places=6)

    def test_two_well_threshold(self):
        for r in (.01,.02,.04):
            c = crossing(r)
            y = contrast(c,r)
            self.assertAlmostEqual(y[1],.95,places=11)
            self.assertGreater(y[0],y[1])
            self.assertGreater(contrast(c*1.01,r)[1],.95)
            self.assertLess(contrast(c*.99,r)[1],.95)
        with self.assertRaises(ValueError):
            crossing(.05)

    def test_unbiased_and_tilted_integrals(self):
        kw = parameters(FOLD)
        for power in (1.5,2.,3.):
            def point(s,r):
                return polynomial(50.,r,s,power,24,32,**kw)
            def error(s):
                both = point(s,.04)[:2]-point(s,-.04)[:2]
                return max(abs(both-contrast(50.,.04)))
            self.assertLess(error(.0001), .3*error(.01))
            self.assertAlmostEqual(point(.0001,0.)[2],.5,delta=1.e-4)

    def test_reproduce_recorded_check(self):
        data = verified(FOLD.parent.parent/"dyn"/"tangent.json")
        self.assertTrue(data["passed"])
        self.assertEqual(len(data["rows"]),12)
        for row in data["rows"]:
            self.assertLess(row["drift"],1.e-11)
            if row["p"]==2. and row["s"]==.0003125:
                self.assertLess(row["max_error"],2.e-5)
        np.testing.assert_allclose(data["target"][:2],contrast(data["c"],data["r"]))


if __name__=="__main__":
    unittest.main()
