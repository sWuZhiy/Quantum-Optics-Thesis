"""Gaussian calibration and hidden perturbations invisible to amplitude bins."""
from math import erfc,exp,sin,cos,pi,sqrt,fsum
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_crossing_scaling_resolution import (
    S,pt,variance,design,scores,classifier,OUT,verified,box,constants)


def gaussian_bin(k,r,m,s):
    c=sqrt(2*s)
    return .5*sum(erfc((k*r-sign*m)/c)-erfc(((k+1)*r-sign*m)/c)
                  for sign in (-1,1))


class Resolution(unittest.TestCase):
    def test_rounding_correction_by_gaussian_integrals(self):
        # The exact coded Gaussian probabilities integrate both corrections.
        C,L=256,64
        s=variance().lo/S
        r=sqrt(C)/L
        for m in (0.,.321,1.65,3.75):
            vals=[(gaussian_bin(k,r,m,s),*map(float,scores(k,L,C)))
                  for k in range(L)]
            self.assertAlmostEqual(fsum(p*x for p,x,y in vals),m*m+s,places=12)
            self.assertAlmostEqual(fsum(p*y for p,x,y in vals),
                                   m**4+6*m*m*s+3*s*s,places=10)

    def test_hidden_signed_tilt_and_fourth_score(self):
        # Gauss-Hermite integration of the unobserved derivative. The
        # perturbation changes F but all convolved bin integrals vanish.
        s=variance().lo/S
        V=3.224
        width=1.6
        k=pi/width
        z,w=np.polynomial.hermite.hermgauss(100)
        pairs=[]
        for m,wt in zip(sqrt(2*s)*z,w/sqrt(pi),strict=True):
            d=2*k*cos(2*k*m)-m/s*sin(2*k*m)
            pairs.append((m,wt*d))
        for j in range(6):
            val=fsum(u*gaussian_bin(j,width,m,s) for m,u in pairs)
            self.assertAlmostEqual(val,0.,places=12)
        score=fsum(u*(m**4+6*m*m*s+3*s*s-6*V*(m*m+s)) for m,u in pairs)
        exact=8*s*k*(3*(V-2*s)+4*s*s*k*k)*exp(-2*s*k*k)
        self.assertGreater(exact,0.)
        self.assertAlmostEqual(score,exact,places=11)

    def test_design_and_guards(self):
        C,L=design(2**100)
        self.assertEqual((C,L),(450,58))
        self.assertFalse(classifier({0:95,12:3,36:2},C,L)["reject"])
        self.assertFalse(classifier({0:10**37},C,L)["reject"])
        large={0:950*10**34,12:30*10**34,36:20*10**34}
        self.assertTrue(classifier(large,C,L)["reject"])
        with self.assertRaises(ArithmeticError):
            classifier({L+1:3},C,L)

    def test_constants_and_hashes(self):
        rec=verified(OUT)
        r=rec["constants"]
        self.assertEqual(r,constants())
        self.assertLess(box(r["design_width2_logN"]).hi,
                        box(r["critical_width2_logN"]).lo)
        self.assertGreater(box(r["design_cap2_over_logN"]).lo,
                           2*box(r["observed_variance"]).hi)
        self.assertGreater(box(r["necessary_levels_over_logN"]).lo,pt(".42").hi)
        self.assertLess(box(r["sufficient_levels_over_logN"]).hi,pt(".81").lo)


if __name__=="__main__":
    unittest.main()
