"""Cross-check the shrinking-window constants independently of interval quadrature."""
from math import erf, exp, sqrt
from pathlib import Path
import sys
import unittest

from scipy.integrate import quad
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"code"/"src"))

from ft_tc_crossing_roots_resources import (
    HERE, I, pt, integral, half, symmetric, verified, box, prob_single,
)


def value(v):
    return sum(map(float, v.pair())) / 2


class FoldResources(unittest.TestCase):
    def test_integrals(self):
        for a in ("-4.38", "0", "4.38"):
            x = pt(a)

            def f(z):
                return exp(-z**4 + float(a)*z*z)

            self.assertAlmostEqual(value(integral(x, pt(".82"), 12)),
                                   quad(f,0,.82,epsabs=1e-13,epsrel=1e-13)[0], places=12)
            self.assertTrue((half(x)-integral(x,pt("3"),32)).hi >= 0)
        for t in (".05","1","2.81"):
            self.assertAlmostEqual(value(symmetric(pt(t))),erf(float(t)/sqrt(2)), places=14)

    def test_optimum(self):
        data = verified(HERE / "detect" / "fold-limits.json")
        self.assertTrue(data["passed"])
        q = data["second"]
        self.assertTrue(float(q["trials"][0]["optimum"][1]) < .95
                        < float(q["trials"][1]["optimum"][0]))

        def score(a):
            def upper(t):
                return quad(lambda z:exp(-z**4+a*z*z),t,5,epsrel=1e-13,epsabs=1e-13)[0]

            def lower(t):
                return quad(lambda z:exp(-z**4-a*z*z),0,t,epsrel=1e-13,epsabs=1e-13)[0]

            t = brentq(lambda z: 2*upper(z) - exp(2*a*z*z)*lower(z), .7, .95, xtol=1e-14)
            return upper(t)/upper(0)*(lower(t)/lower(5))**2 - .95

        trial = brentq(score,4.2,4.6,xtol=1e-14)
        self.assertLess(float(q["critical"][0]),trial)
        self.assertGreater(float(q["critical"][1]),trial)
        f = data["first"]
        self.assertEqual(f["energy_repeats_inclusive"],[1,20])
        self.assertLess(float(f["energy_below_upper"][1]),.95)
        self.assertGreater(float(f["energy_above_lower"][0]),.95)
        rate = box(f["rate"])
        odds = box(f["quantum_odds"])
        for r in [I(odds.lo),pt("1"),I(odds.hi)]:
            self.assertLess(prob_single(200,I(rate.hi),r).hi,pt(".95").lo)
            self.assertGreater(prob_single(233,I(rate.lo),r).lo,pt(".95").hi)

    def test_nonzero_modes(self):
        from ft_tc_crossing_roots_resources_kubo import correction
        fold = verified(HERE/"fold.json")["folds"][1]
        t, d, g, x = (box(fold[k]) for k in ("T","delta","g","x"))
        rec = verified(HERE/"detect"/"optical-limits.json")
        for key, h in (("normal",pt("0")), ("ordered",x.sqrt())):
            first = correction(t,d,g,h)
            self.assertEqual(first, rec[key])
            other = correction(t,d,g,h,32)
            self.assertGreaterEqual(box(other["gain"]).lo,box(first["gain"]).lo)
            self.assertLess(box(other["gain"]).hi,box(first["gain"]).hi)
        self.assertLess(float(rec["optical_below_upper"][1]),.95)
        self.assertGreater(float(rec["optical_above_lower"][0]),.95)
        for rho in map(float, rec["quantum_odds"]):
            for a in map(float,rec["rates"]):
                def target(n):
                    y = exp(n*a)
                    return y*rho/(1+y*rho)*(y/(rho+y))**2 - .95

                n = brentq(target,100,300)
                self.assertLess(float(rec["optical_NW2"][0]),n)
                self.assertGreater(float(rec["optical_NW2"][1]),n)

    def test_fold_inner_band(self):
        from ft_tc_crossing_roots_resources_band import mills
        rec = verified(HERE / "detect" / "band-limits.json")
        self.assertEqual(rec["optical_NW2"],[146,150])
        self.assertGreater(float(rec["normal_min_inner"][0]),.05)
        self.assertGreater(float(rec["joint_lower"][0]),.95)
        for x in ("2.69","3.40"):
            self.assertGreater(value(mills(pt(x))), (1-erf(float(x)/sqrt(2)))/2)
        drift = -float(rec["H_outer_derivative"][1])
        sd = float(rec["field_sd_cap"][1])
        mu, z = drift*sqrt(150/2)/sd, 112.71/sd
        outer = (erf((mu+z)/sqrt(2))-erf((mu-z)/sqrt(2)))/2
        p = float(rec["center_mass_floor"][0])*erf(z/sqrt(2))
        p *= (1-float(rec["outer_mass_cap"][1])*outer)**2
        self.assertGreater(p,float(rec["joint_lower"][0]))


if __name__ == "__main__":
    unittest.main()
