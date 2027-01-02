"""Regression tests for activation, positive powers and sign enclosures."""
import sys
from pathlib import Path
import unittest
from fractions import Fraction as Q
from math import factorial
import numpy as np
from numpy.polynomial import chebyshev as ch

sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "src"))
import ft_tc_threshold_hot as hot
import ft_tc_threshold_cold as cold
import ft_tc_threshold_boxes as boxes
import ft_tc_threshold_witness as witness
from ft_tc_threshold_ritz import coeff,ritz
from ft_tc_threshold_moments import normal,pressure,nodes
from ft_tc_threshold_corridor import coord,ratio,restrict
from ft_tc_threshold_insertions import quotient,spectrum
from ft_tc_threshold_thermal import activated
from ft_tc_threshold_residual import remainder
from ft_tc_return_mechanism_ring import response
from ft_tc_threshold_cone import diagnostics
from ft_tc_threshold_replay import moments
from ft_tc_threshold_subleading import samples


class Bounds(unittest.TestCase):
    def test_affine(self):
        den=hot.ONE
        a=hot.Aff(2*den,den//8,-den//7,den//15)
        for c,f in ((a.inv(),lambda x:1/x),(a.sqrt(),np.sqrt),(a*a,lambda x:x*x)):
            for x in np.linspace(-1,1,11):
                for y in (-1.,1.):
                    for side in (-1,1):
                        z=(a.v+x*a.x+y*a.y+side*a.e)/den
                        self.assertLessEqual(abs(f(z)-(c.v+x*c.x+y*c.y)/den),c.e/den)

    def test_hot_free(self):
        a=hot.series(2)
        for k in range(1,hot.STOP):
            self.assertEqual(a[k][0][0],hot.ONE*2*4**k*factorial(k)//factorial(2*k))
        self.assertGreater(Q(hot.tail()["margin"]),Q(115,1000))

    def test_cold(self):
        d,h=cold.D//4,cold.D//2
        l0,l1,pad,limit=cold.bound6(d,h)
        e=np.linalg.eigvalsh(cold.matrix(6,d,h)/cold.A)
        for l,q in zip([l0,l1],e[:2]):
            self.assertLess(l/cold.A,q)
        self.assertGreater(float(limit),np.log(np.exp(-e/.064).sum())*.064/6-e[0])
        y=cold.witness(2*d,2*h)
        self.assertGreaterEqual(float(cold.trial(y,d,h))+1e-14,
                                np.linalg.eigvalsh(cold.matrix(7,d,h)/cold.A)[0])

    def test_integer_split(self):
        rng=np.random.default_rng(1505)
        for axis in range(3):
            a=rng.integers(-200000000,200000000,size=(4,42,6),dtype=np.int64)
            a.flat[0]+=boxes.S
            for side in (-1,1):
                b=boxes.Box(a).part(axis,side)
                x=rng.uniform(-1,1,(3,9))
                y=x.copy()
                y[axis]=.5*(x[axis]+side)
                v=ch.chebval3d(*x,b.c/boxes.S)-ch.chebval3d(*y,a/boxes.S)
                self.assertTrue(np.max(abs(v))<=b.err/boxes.S)

    def test_partition(self):
        def rule(a):
            if a[0].lo>0:
                return 1,a[0].lo
        p=boxes.prove([boxes.Box.rounded(np.array([.55,.2,.5]))],rule)
        self.assertEqual(len(p["tree"]),2*p["count"]-1)
        self.assertGreater(p["depth"],0)

    def test_gaussian_margins(self):
        a,b=moments()
        self.assertGreater(a,48000000)
        self.assertGreater(b,67000000)


class Transfer(unittest.TestCase):
    def test_ratio(self):
        d,x,t=np.ix_(nodes(3,.14,.38),nodes(6,0.,1.64),nodes(5,.032,.36))
        data=x*(1+d*x+t**2)
        p=coeff(data)
        r=ratio(p)
        np.testing.assert_allclose(coord(r,1,.82,.82),p,atol=1e-13)
        c=restrict(r,(.032,.145))
        self.assertAlmostEqual(ch.chebval3d(.4,.2,.8,c),1+(.26+.12*.4)*.82*1.2+(.032+.113*.9)**2)

    def test_moments(self):
        t=np.array([.1,.3])
        lp,r=normal(.2,t)
        np.testing.assert_allclose(pressure(5,.2,0.,t),5*lp+np.log1p(r**5),atol=1e-13)

    def test_ritz(self):
        j=np.arange(3,13)
        p=np.log(1.7**j+1.2**j+.7**j)
        z,var,sep,_=ritz(p)
        self.assertAlmostEqual(np.exp(z),1.7,11)
        self.assertLess(abs(var),1.e-12)
        self.assertGreater(sep,0)

    def test_insertions(self):
        j=np.arange(3,15)
        u=np.log(2.**j+1.5**j)
        # One scalar filter: no regularization bias. A rank-four regularized
        # proposal need not be stationary for the original quotient.
        q=quotient(14,1,u,.25*j,.5)
        self.assertAlmostEqual(q['px'],.125,11)
        z=quotient(14,4,u,.25*j,.5)
        self.assertLess(abs(z['px']-.125),1e-9)
        self.assertLess(abs(z['variance']),1.e-12)
        h=1e-5
        t=np.array([.09])
        v=spectrum(7,.18,.37,t)[0]
        grad=(pressure(7,.18,.37+h,t)-pressure(7,.18,.37-h,t))/(2*h)
        self.assertAlmostEqual(v[1],grad[0],6)

    def test_support(self):
        a=ch.Chebyshev([.5,.4,-.2])
        w=witness.cross(a,.25)
        self.assertTrue(0<w<.5)
        v,h,s=witness.values(a,w,.25,True)
        self.assertGreater(min(v,h,s.min()),0)
        np.testing.assert_allclose(s,.8)

    def test_residual(self):
        q=remainder(8,.147693,.44)
        u=[v['derivative'] for v in q['budgets']]
        self.assertTrue(max(u)<.02 and min(np.diff(u))>0)

    def test_underflow(self):
        a=response(10,.16,.4)[-1]
        v=activated(10,.16,.4,.07,a,[.00001,.03])
        self.assertLess(v["values"][0]["log10_abs"],-10000)
        self.assertTrue(np.isfinite(v["values"][0]["log10_abs"]))

    def test_cone(self):
        c=np.zeros((2,4,4))
        c[0,0,0]=.51+.32*.59+.45
        c[0,1,0]=.32*.59
        c[0,0,1]=-.45
        z=diagnostics(c,np.array([.42]))
        self.assertAlmostEqual(z["disp_min"][0,0,0],.32)
        self.assertAlmostEqual(z["slope"][0,0,0],(.32*1.18-.18)*1.18)
        self.assertAlmostEqual(z["diff"][0,0,0],-.18*1.18)
        self.assertAlmostEqual(z["gap"][0],.03)

    def test_band(self):
        a=samples(.148,5,.00045,.32,7)
        self.assertTrue(.00045<a["B"]<.0005)
        self.assertTrue(-.1<a["U"]<-.04)
        self.assertTrue(-.6<a["V"]<-.2)


if __name__=="__main__":
    unittest.main()
