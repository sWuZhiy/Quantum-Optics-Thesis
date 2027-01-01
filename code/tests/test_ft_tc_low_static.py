"""Zero-frequency envelope, readout integration and shot diagnostics."""
from math import exp, sqrt
from pathlib import Path
import sys
import unittest

from scipy.integrate import quad

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_low_static import (
    I, ONE, S, VALLEY, box, detuning, integral, locate, monotone, profile,
    ratios, scaled, shape, shot_test,
)


class StaticTests(unittest.TestCase):
    def test_shape_and_gaussian_width_limit(self):
        self.assertFalse(shape(ONE).sign())
        self.assertFalse(shape(I(0)).sign())
        self.assertFalse((shape(VALLEY)-1).sign())
        law = profile(10.)
        self.assertAlmostEqual(law["central_mass"]+2*law["one_side_mass"],1.)
        self.assertAlmostEqual(law["central_mass"],.5,places=5)
        self.assertLess(law["independent_grid_diff"],1e-10)

    def test_window_integrals_cover_quadrature(self):
        w,a = I(scaled(".1")),I(scaled(".75"))
        for i,c in enumerate((0.,1.,1/sqrt(3))):
            ref = quad(lambda y: exp(-.75*shape(y)),c-.1,c+.1)[0]/.2
            coarse,fine = [integral(i,w,a,n) for n in (32,128)]
            self.assertLess(fine.lo/S,ref)
            self.assertLess(ref,fine.hi/S)
            self.assertLess(fine.hi-fine.lo,coarse.hi-coarse.lo)
        with self.assertRaises(ArithmeticError):
            integral(1,w,a,31)
        with self.assertRaises(ArithmeticError):
            monotone(box(["1","4"]),w)

    def test_threshold_and_monotonicity(self):
        w,rate = I(scaled(".1")),I(scaled("1e-12"))
        self.assertGreater(monotone(rate,w).lo,0)
        z = locate(rate,w)
        n0,n1 = z["last_checked_below"],z["first_checked_above"]
        self.assertLess(n0,786450000000)
        self.assertGreater(n1,786440000000)
        self.assertLess(ratios(n0*rate,w).hi,2*S)
        self.assertGreater(ratios(n1*rate,w).lo,2*S)

    def test_exact_fixed_field_response(self):
        p,q,g,t = map(lambda s:I(scaled(s)),(".0001","1e-7",".55",".125"))
        n = 10**12
        r = detuning(p,q,t,g,n)
        for k,sign in (("plus_g_for_log_one",1),("minus_g_for_log_minus_one",-1)):
            shifted = g+box(r[k])
            self.assertFalse((n*p*(1-g*g/(shifted*shifted))/t-sign).sign())
        self.assertFalse((box(r["T_linear_scale"])*n*q/t/t-1).sign())

    def test_conditional_errors(self):
        r = shot_test()
        self.assertLess(r["four_pairs_false_bound"],.04)
        self.assertLess(r["four_pairs_miss_bound"],.026)


if __name__ == "__main__":
    unittest.main()
