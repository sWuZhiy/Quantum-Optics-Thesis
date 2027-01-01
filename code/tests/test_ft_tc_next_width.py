"""Formula tests for the sixth-order signed-root expansion."""
from math import comb, factorial
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
import ft_tc_next_width as width
from ft_tc_fold_correction import Expansion

I, S, ONE, ZERO = width.I, width.S, width.ONE, width.ZERO


class NextWidthTests(unittest.TestCase):
    def test_repeated_time_segments(self):
        # Four equal arguments 3r give exp(-3r)/3!.
        r = width.Series([ZERO,ONE])
        value = width.walk_evaluator(width.Series(0),r)(((0,3),)*4)
        for j,coeff in enumerate(value.c):
            self.assertFalse((coeff*6*factorial(j)-(-3)**j).sign())
            # One unit of uncertainty in each 1/(j+3)! times the number
            # of ways to distribute j repeated nodes over four segments.
            self.assertLessEqual(coeff.hi-coeff.lo,comb(3+j,3)*3**j)

    def test_known_fifth_root_term(self):
        # u=2s+3s² +/- sqrt(s)(1-4s+5s²), multiplied by a nonconstant unit.
        def toy(u,s):
            a = u-2*s-3*s*s
            b = 1-4*s+5*s*s
            return (a*a-s*b*b)*(u+s).exp()
        f = toy(Expansion({(1,0):ONE}),Expansion({(0,1):ONE}))
        def residual(t,d,peak,coeffs):
            return toy(width.Series(coeffs),width.Series([ZERO,ZERO,ONE]))
        with patch.object(width,"periodic_quartic",residual):
            c,m,k,n,h,_ = width.extend(None,None,True,f)
        for value,expected in zip((c,m,k,n,h),(2,2,-4,3,5),strict=True):
            self.assertFalse((value-expected).sign())
            self.assertLess(value.hi-value.lo,10**6)

    def test_simple_root_refinement(self):
        root = width.narrow_root([".2572636162746744",".2572636162746840"],I(S//5),False)
        self.assertLess(root.hi-root.lo,10**21)
        self.assertFalse((root-I(width.scaled(".2572636162746801978364"),
                                width.scaled(".2572636162746801978365"))).sign())
        with self.assertRaises(ArithmeticError):
            width.narrow_root([".25",".250000001"],I(S//5),False)
