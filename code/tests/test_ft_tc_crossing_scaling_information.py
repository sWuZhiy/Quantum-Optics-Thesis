"""Sharp shot cost and identifiability in large normal rings."""
from math import sqrt,pi,erfc,exp,fsum
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_crossing_scaling_information import (
    S,I,pt,abs_shift,cdf,profile,classifier,
    run,verified,box,OUT)


class Information(unittest.TestCase):
    def test_normal_integral_and_shot_cost(self):
        r=verified(OUT)
        self.assertEqual(r["plans"],run()["plans"])
        z=box(r["normal_quantile"])
        self.assertLess(cdf(I(z.lo)).hi,pt(".95").lo)
        self.assertGreater(cdf(I(z.hi)).lo,pt(".95").hi)
        u=box(r["U_coefficient"])
        coeff=box(r["plans"]["width_0"]["shots_per_N2"])
        self.assertFalse((coeff-32*z*z/(3*u*u)).sign())
        self.assertLess(box(r["critical_levels"]).hi,pt(".019").lo)
        self.assertFalse(r["plans"]["width_500"]["attainable_at_n2"])
        self.assertGreater(box(r["trinary"]["score"]).lo,pt(".058").lo)

    def test_coarse_graining_constant_from_exact_bin_probabilities(self):
        # V=1. Move each chi-square bin to its point nearest 3.
        errors=[]
        for w in (.04,.01,.0025,.000625):
            at=1.
            y=[]
            for k in range(round(80/w)):
                tail=erfc(sqrt((k+1)*w/2))
                p=at-tail
                x=max(k*w,min(3.,(k+1)*w))
                y.append((p,x))
                at=tail
            mu=fsum(p*x for p,x in y)
            loss=(3*mu*mu-fsum(p*x*x for p,x in y))/w
            errors.append(abs(loss-abs_shift().lo/S))
        self.assertLess(errors[-1],.03)
        self.assertLess(errors[-1],errors[0])

    def test_gaussian_clipping_constant(self):
        ratios=[]
        for x in (5,10,20):
            phi=exp(-x*x/2)/sqrt(2*pi)
            mass=erfc(x/sqrt(2))
            m2=2*x*phi+mass
            m4=2*x**3*phi+3*m2
            loss=m4-6*m2-(x**4-6*x*x)*mass
            ratios.append(loss/(8*x*phi))
        self.assertLess(abs(ratios[-1]-1),.015)
        self.assertLess(abs(ratios[-1]-1),abs(ratios[0]-1))

    def test_conditional_hermite_projection(self):
        def H(x):
            return x**4-6*x*x+3
        for ratio in (.2,.5,.9):
            for x in (-3.,-.2,1.,2.75):
                y=fsum(p*H(sqrt(ratio)*x+sqrt(1-ratio)*z)
                       for p,z in ((1/6,-sqrt(3)),(2/3,0),(1/6,sqrt(3))))
                self.assertAlmostEqual(y,ratio**2*H(x),places=12)

    def test_quadratic_profile_and_conservative_finite_gate(self):
        unit=10**18
        yes={0:8*unit,3000:unit,11500:unit}
        no={0:unit,3000:4*unit,11500:5*unit}
        self.assertTrue(classifier(yes,14,60)["reject"])
        self.assertFalse(classifier(no,14,60)["reject"])
        self.assertFalse(classifier({0:8,3000:1,11500:1},14,60)["reject"])
        # With only two distinct bins, the regression residual vanishes.
        self.assertLessEqual(profile({0:5,44:1},8,4)[3].hi,0)
        with self.assertRaises(ArithmeticError):
            profile({256:8},8,4)


if __name__=="__main__":
    unittest.main()
