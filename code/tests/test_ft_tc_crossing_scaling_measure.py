"""Independent checks of finite-ring, response, and detector enclosures."""
from fractions import Fraction
from math import erf, exp, sqrt
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_crossing_fredholm import I,S,ONE,ZERO,pt,power,zero
from ft_tc_crossing_scaling_activity import Static,poly,ritz,convex_sites
from ft_tc_crossing_scaling_response import third,modes,response
from ft_tc_crossing_scaling_measure import (
    DEST,JOBS,Envelope,bounds,cdf,convolution,envelope,kernel,shifted)
from ft_tc_crossing_scaling_samples import ratio,cut
from ft_tc_crossing_roots_response import pair_floor
from ft_tc_upper_join import verified,box


def words(n):
    """Dense Pauli sums, independent of the imaginary-time representation."""
    state=np.arange(1<<n)
    def make(pattern):
        v=np.zeros((1<<n,1<<n),complex)
        for i in range(n):
            signs=np.ones(1<<n,complex)
            flipped=state.copy()
            for k,x in enumerate(pattern):
                bit=1<<((i+k)%n)
                if x in "YZ":
                    signs*=1-2*((state&bit)>0)
                if x in "XY":
                    flipped^=bit
                if x=="Y":
                    signs*=1j
            v[flipped,state]+=signs
        return v
    return make


class FiniteQuadrature(unittest.TestCase):
    def test_static_enclosures(self):
        t=.16
        d=.04482
        m=1/(16*.427**2)
        st=Static(pt(".16"),pt(".04482"),1/(16*power(pt(".427"),2)))
        lam=zero(st.beta,st.d)[0].lo/S
        h=.35
        x=pt(".1225")
        for n in range(1,7):
            p=words(n)
            H=-.2*p("ZZ")+d/2*p("Z")+h/2*p("X")
            # At n=1 the repeated-site ZZ product is the identity.
            expected=np.sum(np.exp(-np.linalg.eigvalsh(H)/t))/lam**n
            got=poly(st.raw[n],x)
            self.assertLessEqual(got.lo/S,expected*(1+1e-12))
            self.assertGreaterEqual(got.hi/S,expected*(1-1e-12))
            if n>=3:
                val=expected*exp(-n*m*h*h/t)
                weight=st.ring(x,n)[0]
                self.assertLessEqual(weight.lo/S,val+1e-12)
                self.assertGreaterEqual(weight.hi/S,val-1e-12)
        tiles=convex_sites(st,72,pt(".25"),50,58)
        for i in (0,15,32,47):
            # Check a second upper/lower construction for an interior point.
            weight=st.ring(pt(".25")*power((2*i+1)*ONE/100,2),72)[0]
            self.assertFalse((tiles[i]-weight).sign())

    def test_cubic_filter(self):
        for vals in (("1.3",".7",".2",".08"),("1.85",".9",".6",".3",".1",".05")):
            t=[ZERO]+[sum(power(pt(z),j) for z in vals) for j in range(1,9)]
            l,h=ritz(t)
            self.assertLessEqual(l.lo,pt(vals[0]).lo)
            self.assertGreaterEqual(h.hi,pt(vals[0]).hi)
            self.assertLess((h-l).hi,S//100)

    def test_third_moment_and_response(self):
        for n,h in ((5,.17),(6,.35)):
            p=words(n)
            j,d=.2,.02241
            beta=6.25
            H=-j*p("ZZ")+d*p("Z")+h*p("X")/2
            B=p("X")/2
            def comm(a,b):
                return a@b-b@a
            L=1j*comm(H,B)
            exact=comm(L,comm(H,L))
            test=((32*j**3+24*d*d*j)*p("ZZ")-(24*d*j*j+4*d**3)*p("Z")
                  -24*d*j*j*p("ZZZ")-(16*j**3+8*d*d*j)*p("YY")
                  +8*d*j*j*(p("ZYY")+p("YYZ"))
                  -16*j*(j*j*p("ZXXZ")-d*j*(p("ZXX")+p("XXZ"))+d*d*p("XX"))
                  +h*(-(16*j*j+2*d*d)*p("X")+6*d*j*(p("XZ")+p("ZX"))
                      -8*j*j*(p("YXY")+p("ZXZ"))))
            np.testing.assert_allclose(test,exact,atol=3e-15)
            E,R=np.linalg.eigh(H)
            w=np.exp(-beta*E)
            w/=w.sum()
            gap=E[None,:]-E[:,None]
            mass=(w[:,None]-w[None,:])*gap*abs(R.conj().T@B@R)**2/n
            p1=mass.sum()
            p3=(mass*gap*gap).sum()
            z=pair_floor(pt("6.25"),pt(str(h)),pt(".04482"))
            self.assertLess(z["first"].lo/S,p1)
            self.assertLess(p3,third(pt(str(p1)),pt(str(h)),pt(".04482"),z["zz"]).hi/S)
            wts=modes(pt("6.25"),8)
            truth=sum(float(v.lo/S)*np.sum(mass/(gap*gap+nu.lo/S)) for nu,v in wts)
            cost=third(z["first"],pt(str(h)),pt(".04482"),z["zz"])
            self.assertLess(response(z["first"],cost,wts).hi/S,truth)

    def test_integral_and_packing(self):
        for y in ("0",".0325",".0625","1.234","3.45","9.98","10","12.5"):
            self.assertAlmostEqual(cdf(pt(y)).lo/S,erf(float(y)/sqrt(2))/2,places=14)
        a=[S//3,2*S,7,S**2]
        b=[2*S,47,0,5*S]
        brute=[sum(x*y for i,x in enumerate(a) for j,y in enumerate(b) if i+j==k)
               for k in range(len(a)+len(b)-1)]
        self.assertEqual(convolution(a,b),brute)
        # A uniform even density on [-1,1] against a centered normal of width .2.
        ga=kernel(60,pt(".2"),120)
        src=[ONE]*60
        lo=envelope(src,[p.lo for p in ga],False)
        hi=envelope(src,[p.hi for p in ga],True)
        for k in (0,10,50,60,72,110):
            for dy in (.1,.5,.9):
                y=(k+dy)/60
                exact=(erf((y+1)/sqrt(.08))-erf((y-1)/sqrt(.08)))/2
                self.assertLessEqual(lo[k]/S,exact+1e-14)
                self.assertGreaterEqual(hi[k]/S,exact-1e-14)
        # Second, fourth, sixth, eighth moments of the sum of two Rademachers.
        self.assertEqual([v.lo//S for v in shifted([ONE]*5,[ONE]*5)],[1,2,8,32,128])

    def test_exact_density_sign_and_tail(self):
        e=Envelope([S]*20,[S]*20,[ZERO]*5,20)
        self.assertFalse((ratio(e,1)-ONE/3).sign())
        self.assertFalse((ratio(e,2)-ONE/5).sign())
        hi=cut(e,pt(".25"))
        self.assertFalse((hi[0]-pt(".875")/3).sign())
        sign,gap,proof=bounds(e,8)
        self.assertEqual(sign,1)
        self.assertFalse((box(proof["U"])-pt(".4")).sign())
        self.assertLessEqual(gap.lo,(2*ONE/15).hi)
        sparse=[S]*5+[0]*13+[S//10]*2
        e=Envelope(sparse,sparse,[ZERO]*5,20)
        self.assertGreater(e.above(3*ONE)[0],0)

    def test_records_and_detector_budgets(self):
        for group,settings in JOBS.items():
            record=verified(DEST/(group+".json"))
            self.assertTrue(record["passed"])
            for row,job in zip(record["rows"],settings,strict=True):
                self.assertEqual(row["N"],job[0])
                self.assertEqual(box(row["hot"]["proof"]["U"]).sign(),1)
                self.assertEqual(box(row["cold"]["proof"]["U"]).sign(),job[-1])
                self.assertEqual(row["hot"]["g"],row["cold"]["g"])
                self.assertEqual(row["hot"]["delta"],row["cold"]["delta"])
                for pair in row["sampling"]["detectors"]:
                    self.assertEqual(pair["hot"]["step"],pair["cold"]["step"])
                    for label in ("cold","hot"):
                        v=pair[label]
                        gap=Fraction(row[label]["proof"]["abs_gap_lower"][0])
                        def val(k):
                            return Fraction(v[k][1])
                        self.assertLess(2*val("radius")+val("bias_minus")+val("bias_plus"),gap)
                        self.assertLess(val("sign_only")+max(val("bias_minus"),val("bias_plus")),gap)
                        n=v["chebyshev"]
                        s=val("variance_w")
                        self.assertLessEqual(40*(val("V")/n+18*s*s/(n*(n-1))),val("radius")**2)
                        mu=val("mu")
                        cap=val("cap")
                        for rule,rad,prefix in (("bernstein","radius",""),
                                                ("classification","sign_only","class_")):
                            n=v[rule]
                            x,y=val(prefix+"r1"),val(prefix+"r2")
                            self.assertLessEqual(x+3*y*y,val(rad))
                            self.assertGreaterEqual(n*x*x,Fraction("10.16")*(
                                val("V")+(cap**2+9*mu**2)*x/3))
                            self.assertGreaterEqual(n*y*y,Fraction("10.16")*(s+cap*y/3))


if __name__=="__main__":
    unittest.main()
