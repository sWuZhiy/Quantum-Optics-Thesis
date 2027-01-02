"""Independent checks of the low-field infinite-chain pressure exclusion."""
from fractions import Fraction as F
import gzip
import json
import math
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_descent_again_zero import BASE,DC,WIDTH
from ft_tc_descent_again_reference import REF,CEILING,Orbit,sha
from ft_tc_descent_again_probe import (Point,ip,load,lam0,S,N,mass_poly,evaluate)
from ft_tc_descent_again_moments import DEPTH,ORDER
from ft_tc_descent_again_cover import EPS,B0,B1,high
from ft_tc_descent_again_long import LongPoint
from ft_tc_descent_again_open import spectrum
from ft_tc_descent_again_heat import cold,witness,normal,COLD,NEXT,WITNESS,LOWER
from ft_tc_descent_again_spacing import run as separation
from ft_tc_upper_join import verified


def record(key):
    return verified(BASE/(key+".json"))


def dense(n,x,d,ends=None):
    """Spin basis without symmetry reduction or integer moments."""
    h=np.sqrt(x)
    a=np.zeros((1<<n,1<<n))
    for i in range(1<<n):
        spins=[2*((i>>j)&1)-1 for j in range(n)]
        a[i,i]=sum(spins)*d/2
        if ends is not None:
            a[i,i]+=ends*(spins[0]+spins[-1])/2
        for j,s in enumerate(spins):
            if j+1<n or ends is None:
                a[i,i]-=.2*s*spins[(j+1)%n]
            a[i,i^(1<<j)]=-h/2
    e,v=np.linalg.eigh(a)
    u=(e-(v*v).T@np.diag(a))/(2*x)
    return e,u


class Again(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table,_=load(BASE)

    def test_positive_rays(self):
        row=record("reference")
        self.assertEqual(row["payload"],sha(BASE/"positive.jsonl.gz"))
        self.assertEqual(list(map(F,row["reference"])),[REF,CEILING])
        self.assertGreater(float(REF),.1166)
        self.assertLess(float(CEILING),.1169)
        for panel in row["rows"]:
            self.assertGreater(F(panel["upper_gap"]),0)
            for item in panel["outside"]:
                self.assertGreater(F(item["chord"]),0)
        # Rebuild selected uncompressed residual rows independently.
        with gzip.open(BASE/"positive.jsonl.gz","rt",encoding="ascii") as src:
            next(src)
            next(src)
            (n,d,h),v=json.loads(next(src))
        self.assertEqual(n,16)
        d,h=F(d),F(h)
        g=Orbit(n)
        E=g.energy(v,d,h)
        index={s:i for i,s in enumerate(g.reps)}
        def at(i):
            word=bin(i+(1<<n))[3:]
            rep=min(int(a[j:]+a[:j],2) for a in (word,word[::-1]) for j in range(n))
            return v[index[rep]]
        for i in [0,217,680,2822,44283,(1<<n)-1]:
            walls=sum(((i>>j)^(i>>((j+1)%n)))&1 for j in range(n))
            q=(d*i.bit_count()+F(2,5)*walls)*at(i)-h/2*sum(at(i^(1<<j)) for j in range(n))
            self.assertGreaterEqual(q,E*at(i))

    def test_trace_and_derivative(self):
        for b,x in ((F(1),F("3.8")),(F(8),F(".43")),(F("11.25"),F(".428"))):
            obj=(Point if b<=8 else LongPoint)(self.table,b)
            values=obj.moments(x)
            for n in (1,2,4,6):
                e,u=dense(n,float(x),float(DC))
                p=np.exp(-float(b)*e)/(obj.lam.lo/S)**n
                self.assertAlmostEqual(values[n].lo/S/p.sum(),1.,places=11)
                if b>8:
                    w=evaluate(obj.weighted[n-1],ip(x))
                    self.assertAlmostEqual((w.lo/S)/(-float(b)*p@u/n),1.,places=11)

    def test_warm_remainders(self):
        # Real beta up to 8, Cauchy circle beta*sqrt(edge) <= 8.
        majorant=N*(B1*(F(".2")+DC/2)+4)
        self.assertLess(majorant,50)
        self.assertLess(2*50,DEPTH+2)
        self.assertLess(S*(2<<N)*50**(DEPTH+1),math.factorial(DEPTH+1))
        j=ORDER+1
        self.assertLess(2*(N*4)**2,(2*j+1)*(2*j+2))

    def test_seams(self):
        c,t=record("cover"),record("tail")
        self.assertEqual(c["hot_margin"],high())
        self.assertGreater(F(high()),0)
        edge=B0
        for row in c["rows"]:
            a,b=map(F,row["beta"])
            self.assertEqual(edge,a)
            self.assertGreater(b,a)
            self.assertLess(F(row["s"]),F(row["X"]))
            for w in row["endpoints"]:
                self.assertGreater(F(w["margin"]),0)
                self.assertGreater(16*F(w["m"])**2*w["edge"],1)
            edge=b
        self.assertEqual(edge,B1)
        for panel,end,eps in zip(t["panels"],(F("10.4"),F("11.25")),(EPS,EPS/10),strict=True):
            self.assertEqual(list(map(F,panel["d"])),[DC-2*eps,DC+2*eps])
            for row in panel["rows"]:
                a,b=map(F,row["beta"])
                self.assertEqual(edge,a)
                self.assertGreater(b,a)
                self.assertGreater(min(map(F,row["reserves"])),0)
                self.assertGreater(min(F(v) for r in row["secants"] for v in r),0)
                edge=b
            self.assertEqual(edge,end)

    def test_stationary_obstruction(self):
        # At an interior beta and the lower longitudinal face, compute the
        # actual flip trace directly, including the compensation on that face.
        for panel in record("tail")["panels"]:
            w=panel["rows"][-1]
            a,b=map(F,w["beta"])
            u=.39
            t=(1-u)*float(a)+u*float(b)
            d=F(panel["d"][0])
            eps=float(DC-d)/2
            x=float(F(w["X"]))
            m,r=map(F,w["z"])
            z=(1-u)*float(m)+u*float(r)
            log0=(1-u)*math.log(lam0(a).lo/S)+u*math.log(lam0(b).lo/S)
            q=mass_poly(w["roots"],N-2*len(w["roots"]))
            f=0.
            for n,c in enumerate(q):
                if not c:
                    continue
                e,dx=dense(n,x,float(d))
                f-=c*t/n*(np.exp(-e*t-n*(log0+z*x-t*eps))@dx)
            residual=z-f/sum(q)
            self.assertGreater(residual,min(map(float,w["reserves"]))*math.exp(-8*max(m,r)*x))

    def test_latent(self):
        item=record("heat")
        c,upper=cold(Point(self.table,NEXT))
        w,lower=witness(Point(self.table,WITNESS),Point(self.table,LOWER))
        self.assertLess(upper/S,.001678)
        self.assertGreater(lower/S,.002110)
        self.assertGreater(F(item["margin"]),F(".00043"))
        self.assertEqual(c["Q_abs_upper"],item["cold"]["Q_abs_upper"])
        self.assertEqual(w["Q_lower"],item["witness"]["Q_lower"])
        for beta in (COLD,NEXT,WITNESS,LOWER):
            p,h,rho=normal(beta)
            for d in (float(DC-WIDTH),float(DC),float(DC+WIDTH)):
                def logroot(b):
                    v=math.exp(-b*d)
                    u=math.exp(-b*(.8+d)/2)
                    return np.log(np.linalg.eigvalsh([[1,u],[u,v]]))
                b=float(beta)
                small,large=logroot(b)
                pressure=large/b
                heat=pressure-(logroot(b+.0001)[1]-logroot(b-.0001)[1])/.0002
                for y,x in ((p,pressure),(h,heat),(rho,math.exp(small-large))):
                    self.assertLessEqual(y.lo/S-1e-11,x)
                    self.assertLessEqual(x,y.hi/S+1e-11)

    def test_open_chain(self):
        d=float(DC)
        x=.428
        for bias in (0.,.25):
            e,u=dense(6,x,d,bias)
            a,c=spectrum(6,np.sqrt(x),d,bias)
            idx=a.argsort()
            np.testing.assert_allclose(a[idx],e[1:]-e[0],atol=2e-12)
            np.testing.assert_allclose(c[idx],u[1:]-u[0],atol=2e-11)
        data=record("open")["rows"][1]
        low={(s["L"],s["end"]):s for s in data["local"] if s["T"]==.04}
        self.assertGreater(low[8,0.]["increment"],0)
        for key in ((11,0.),(11,.25),(11,.4)):
            self.assertLess(low[key]["increment"],0)

    def test_spacing(self):
        item=record("spacing")
        replay=separation(BASE)
        for name in ("gap","lower","upper"):
            self.assertEqual(item[name],replay[name])
        self.assertEqual(F(item["gap"]),F(141,13000))
        self.assertGreater(F(item["lower"]),F(".002926"))
        self.assertLess(F(item["upper"]),F(".002873"))

    def test_loss(self):
        item=record("loss")
        self.assertEqual(F(item["minimum_loss"]),REF-F(item["cap"]))
        self.assertGreater(F(item["minimum_loss"]),F(".0011"))
        self.assertLess(F(item["T_min"]),F(".107"))
        self.assertGreater(F(item["high"]),0)
        edge=B0
        for row in item["warm"]+item["low"]:
            a,b=map(F,row["beta"])
            self.assertEqual(edge,a)
            self.assertGreater(b,a)
            if b<=B1:
                for endpoint in row["endpoints"]:
                    self.assertGreater(F(endpoint["margin"]),0)
            else:
                self.assertGreater(min(map(F,row["reserves"])),0)
            edge=b
        self.assertEqual(edge,1/F(item["T_min"]))


if __name__=="__main__":
    unittest.main()
