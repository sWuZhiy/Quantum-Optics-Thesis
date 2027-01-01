"""Independent checks of open traces and small-field maximum enclosures."""
from decimal import Decimal, localcontext
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_pocket_numeric import (I, S, TEMP, bracket, errors, extend_powers,
                                  initial_powers, open_trace, response, scaled,
                                  segment_moments, sextic_box, zero_block)


class PocketTests(unittest.TestCase):
    def test_integer_recurrence(self):
        # Unshifted diagonal 0, two independent flips. Eigenvalues are
        # {2t,0,0,-2t}; the only nonzero coefficient occurs at degree p/2.
        trace = extend_powers(initial_powers([0]*4,2,8),18)
        for p in range(1,19):
            for k, value in enumerate(trace[p]):
                self.assertEqual(value,2*(2**p) if p==2*k else 0)
        # A shifted single site with asymmetric diagonal.
        trace = extend_powers(initial_powers([3,7],1,8),16)
        # At t=3 its eigenvalues are 5 +/- sqrt(13).
        a,b=2,10
        for p in range(1,17):
            self.assertEqual(sum(c*9**k for k,c in enumerate(trace[p])),b)
            a,b=b,10*b-12*a

    def test_single_spin_fixed_ends(self):
        # At J=-.2, Delta=.8 and left=right=+1 the internal spin sees
        # exactly zero longitudinal field. The x^k coefficient follows
        # from 2*cosh(beta*h/2) times the constant boundary weight.
        t,d=I(scaled(".25")),I(scaled(".8"))
        lam,_=zero_block(t,d)
        vals=open_trace(t,d,1,1,1,5,150,lam)
        with localcontext() as ctx:
            ctx.prec=95
            u,v,w=((Decimal(s)).exp() for s in ("2.4","-.8","-.8"))
            exact_lam=(u+v+((u-v)**2+4*w*w).sqrt())/2
            term=2*Decimal("-1.6").exp()/(exact_lam**2)
            for k,v in enumerate(vals):
                self.assertLessEqual(Decimal(v.lo)/S,term)
                self.assertGreaterEqual(Decimal(v.hi)/S,term)
                term*=Decimal(4)/((2*k+1)*(2*k+2))

    def test_first_three_coefficients(self):
        t=I(scaled(TEMP))
        for d in (I(scaled(".40024")),I(scaled(".2"))):
            reference=sextic_box(t,d)
            trace=response(segment_moments(t,d,3,200),t)
            for k,v in zip(("a2","a4","a6"),trace,strict=True):
                self.assertEqual((reference[k]+v).sign(),0)
                self.assertLess(v.hi-v.lo,10**25)

    def test_isolation_and_veto(self):
        # Exact R(x) = 1 + x/10000 - x^2. A positive tail budget adds
        # symmetric uncertainty without changing the true maximum.
        c=[I(scaled(v)) for v in ("1",".0001","-1")]
        row=bracket(c,I(scaled(".05")),I(S),I(scaled(".01")))
        for k,exact in (("x",".00005"),("gain",".0000000025")):
            l,u=map(scaled,row[k])
            self.assertLessEqual(l,scaled(exact))
            self.assertGreaterEqual(u,scaled(exact))
        with self.assertRaises(ArithmeticError):
            bracket(c,I(scaled(".002")),I(S),I(scaled(".01")))
        with self.assertRaises(ArithmeticError):
            errors(I(S),3,I(S),I(S))
