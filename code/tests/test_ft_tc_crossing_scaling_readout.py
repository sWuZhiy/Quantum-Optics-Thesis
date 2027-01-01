"""Physical quadrature: dynamic quartic, blind fit, and size reversal."""
from math import cos,exp,sqrt,tanh
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_crossing_fredholm import S,mid,pt
from ft_tc_crossing_scaling_asymptotic import (
    real_kernel,estimate,monotonicity,OUT as ASYMPTOTIC)
from ft_tc_crossing_scaling_blind import (
    OUT as BLIND,DEST,trig,observe,decision)
from ft_tc_upper_join import verified,box


def compare(n=5,k=1):
    beta=6.25
    T=pt(".16")
    states=np.arange(1<<n)
    z=1-2*((states[:,None]>>np.arange(n))&1)
    den=100000
    energies=(-20000*(z*np.roll(z,1,axis=1)).sum(axis=1)+2241*z.sum(axis=1))
    E=energies/den
    p=np.exp(-beta*E)
    p/=p.sum()
    B=np.zeros((len(E),)*2)
    for i in range(n):B[states,states^(1<<i)]=.5
    def susc(h):
        e,r=np.linalg.eigh(np.diag(E)+h*B)
        wt=np.exp(-beta*e)
        wt/=wt.sum()
        gap=e[None,:]-e[:,None]
        return ((wt[:,None]-wt[None,:])*gap*(r.T@B@r)**2/
                (gap*gap+(2*np.pi*k/beta)**2)).sum()/n
    h=.004
    actual=(16*susc(h/2)-susc(h)-15*susc(0))/(3*h*h)
    kernel=real_kernel(T)
    coeff=[0,0,0]
    scale=S//den
    for idx,w in enumerate(p):
        gaps=[int(energies[idx^(1<<i)]-energies[idx])*scale for i in range(n)]
        def item(nodes,m):
            return mid(kernel(nodes,m)).lo/S
        for i,a in enumerate(gaps):
            coeff[0]+=w*item((0,a,0),0)
            coeff[1]+=w*item((0,a,0),k)
            coeff[2]+=w*item((0,a,0,a,0),k)
            for j,b in enumerate(gaps[:i]):
                both=int(energies[idx^(1<<i)^(1<<j)]-energies[idx])*scale
                for x,y in ((a,b),(b,a)):
                    coeff[2]+=w*sum(item(q,k) for q in ((0,x,0,y,0),(0,x,both,y,0),(0,x,both,x,0)))
    a,b,c=coeff
    pred=(c-a*b)/(8*n*beta)
    return actual,pred


class ReadoutLimits(unittest.TestCase):
    def test_polarized_kernels_against_spectral_derivative(self):
        # The full finite-ring frequency insertion in a fourth-order
        # flip expansion must equal the h^2 coefficient of chi_k(h).
        for n,k in ((4,2),(5,1)):
            direct,series=compare(n,k)
            self.assertAlmostEqual(direct,series,places=8)

    def test_asymptotic_points_and_signs(self):
        r=verified(ASYMPTOTIC)
        self.assertTrue(r["passed"])
        panel=r["window"]
        self.assertEqual(monotonicity(box(panel["T"])),panel)
        self.assertLess(box(panel["dynamic_slope"]).hi,0)
        self.assertLess(box(r["dynamic_root"]).hi,box(r["static_root"]).lo)
        self.assertLess(box(r["cold"]["physical_NU"]).hi,0)
        self.assertGreater(box(r["hot"]["physical_NU"]).lo,0)
        a=r["opposite"]
        self.assertEqual(estimate(box(a["T"])),a)
        self.assertLess(box(a["static_NU"]).hi,0)
        self.assertGreater(box(a["physical_NU"]).lo,0)
        # A second truncation is broader and must overlap the same limit.
        warm=estimate(pt(".214"),12)
        self.assertFalse((box(warm["physical_NU"])-box(r["hot"]["physical_NU"])).sign())

    def test_raw_harmonics(self):
        sample=["-13.52","0",".00042","2.52","5.0"]
        n,means=observe(sample,".72")
        for j,x in enumerate(means,1):
            direct=sum(cos(j*.72*float(q)) for q in sample)/n
            self.assertAlmostEqual(x.lo/S,direct,places=14)
        self.assertEqual(trig(pt("0"))[0].sign(),1)
        self.assertFalse(decision(*observe(["1000"]*10,".8"),".8",".16")["reject"])

    def test_unknown_mixture_amplitude(self):
        T,k=.16,.5
        V=.5/tanh(.5/T)
        def values(p,A):
            return [str(exp(-.5*V*(j*k)**2)*(1-p+p*cos(k*j*A))) for j in (1,2,3)]
        for a in (0,1.1,4.17,6.0,14.8):
            for p in (0,.17,.83,1):
                result=decision(10**10,values(p,a),".5",".16")
                self.assertFalse(result["reject"])
        # The same two low moments could be fit by a three-location model
        # for a Gaussian hidden variable, but the harmonics discriminate it.
        broad=[str(exp(-.5*(V+6)*(j*k)**2)) for j in (1,2,3)]
        result=decision(10**6,broad,".5",".16")
        self.assertTrue(result["reject"])
        self.assertGreater(box(result["rms"]).lo,0)

    def test_blind_and_reversal_records(self):
        m=verified(BLIND)
        r=verified(DEST/"turnback.json")
        rows=m["rows"]+[x["cold"]["blind"] for x in r["rows"]]
        for item in rows:
            k=box(item["frequency"])
            eps=box(item["eps"])
            self.assertGreater(box(item["normalized"]).lo,2*eps.hi)
            self.assertGreaterEqual((eps*eps*item["shots"]).hi,pt("9.58").lo)
            self.assertGreater(box(item["score"]).lo,0)
            rms=box(item["rms"])
            self.assertFalse((2*k*k*rms*rms-box(item["score"])).sign())
        u=[box(w["U"]) for w in r["cold_summary"]]
        self.assertGreater(u[0].lo,0)
        self.assertLess(u[2].hi,u[1].lo)
        self.assertLess(u[2].hi,u[3].lo)
        self.assertLess(u[4].mag(),-u[2].hi)


if __name__=="__main__":
    unittest.main()
