"""Quantitative reentrance checks, including an independent thermal derivative."""
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))

from ft_tc_strong_window_fold import (T, X, R, POWER, UP, asymptotic, box, point, pm,
    response, verified, uniform, contour, exterior, third, tail)


class ContinuousWindow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = ROOT/"results/runs/2027-01-01-ft-tc-strong"
        cls.sections = verified(folder/"window.json")["sections"]
        cls.rows = verified(folder/"window-fold.json")["cases"]

    def test_thermal_derivative_and_landmarks(self):
        for section,row in zip(self.sections,self.rows,strict=True):
            d = point(row["delta"])
            t = box(row["T_min"])
            self.assertEqual(row["delta"],section["delta"])
            h = point("1e-6")
            secant = (response(t+h,d).dd-response(t-h,d).dd)/(2*h)
            control = third(t+pm(h),d)
            self.assertFalse((secant-control).sign())
            self.assertLess(control.hi,0)
            self.assertEqual(row["disk"],contour(d))
            self.assertEqual(row["exterior"],exterior(section))
            q = asymptotic(section)
            self.assertEqual(row["uniform"],uniform(section,q,row["shape"]))
            self.assertGreater(q["separation"].lo,0)

    def test_tail_formula_against_differentiated_series(self):
        x,r = F(X.pair()[0]),F(R.pair()[0])
        for j,deriv in ((0,2),(1,1),(2,1)):
            m = F(POWER[j].pair()[1])
            k = 3 if j==2 else 4
            for term in (x,x/7):
                loss = tail(point(str(term)) if term==x else X/7,j,k,deriv==2)
                total = sum(m*n*(n-1 if deriv==2 else 1)*term**(n-deriv)/r**n
                            for n in range(k,17))
                self.assertLess(total,F(loss.pair()[1]))
                self.assertLess(F(loss.pair()[1])-total,F(1,10**26))

    def test_observables_without_known_coupling(self):
        for row in self.rows:
            for probe in row["profiles"]:
                left,right,peak,middle = (box(probe[k]) for k in
                                          ("T_entry","T_exit","peak_T","T_midpoint"))
                self.assertLess(left.hi,peak.lo)
                self.assertLess(peak.hi,middle.lo)
                self.assertLess(middle.hi,box(row["T_min"]).lo)
                self.assertLess(box(row["T_min"]).hi,right.lo)
                self.assertGreaterEqual(left.lo,T.lo)
                self.assertLessEqual(right.hi,T.hi)
                self.assertLessEqual(box(probe["step"]).hi,UP.hi)
                for name,num in (("signal_per_width2",box(probe["peak_density"])),
                                 ("advance_per_width2",middle-peak)):
                    q = num/((right-left)*(right-left))
                    self.assertFalse((q-box(probe[name])).sign())
                    bound = box(row["uniform"][name])
                    self.assertLessEqual(bound.lo,q.lo)
                    self.assertGreaterEqual(bound.hi,q.hi)
