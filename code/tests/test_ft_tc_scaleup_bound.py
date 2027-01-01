"""Independent small-system and quadrature checks of the nonzero-mode bounds."""
from pathlib import Path
import math
import sys
import unittest

import numpy as np
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_scale_field import box, point
from ft_tc_scaleup_bound import masses, log_cost, prepare, trial
from ft_tc_scaleup_bound_active import ring
from ft_tc_scaleup_bound_modes import levels, response, modes, dynamic, majorants
from ft_tc_strong_chart import Strong
from ft_tc_strong_size_mean import bounds, placement
from ft_tc_upper_join import verified

RUNS=ROOT/"results"/"runs"
S=RUNS/"2027-01-01-ft-tc-strong"
DATA=RUNS/"2027-01-01-ft-tc-scaleup"/"bound"/"means.json"


def dense(k,h,periodic=False,d=.3985):
    # Full Hilbert space. Take the down-vacuum energy as zero.
    states=np.array([[1 if (i>>j)&1 else -1 for j in range(k)] for i in range(2**k)])
    if periodic:
        bonds=(states*np.roll(states,1,axis=1)-1).sum(axis=1)
    else:
        bonds=(states[:,1:]*states[:,:-1]-1).sum(axis=1)-states[:,0]-states[:,-1]-2
    y=d/2*(states+1).sum(axis=1)-.2*bonds
    V=((states[:,None,:]!=states[None,:,:]).sum(axis=-1)==1)*.5
    E,U=np.linalg.eigh(np.diag(y)+h*V)
    return E,U.T@V@U


def spectral(k,h,beta,n,periodic=False):
    E,V=dense(k,h,periodic)
    p=np.exp(-beta*E)
    diff=E[:,None]-E[None,:]
    w2=(2*math.pi*n/beta)**2
    return p.sum(),np.sum((p[None,:]-p[:,None])*diff/(diff**2+w2)*V**2)


class ModeTests(unittest.TestCase):
    def test_two_open_clusters(self):
        for x in ("0",".0018",".006"):
            for b in ("7.2","8"):
                a,one,two=levels(point(".3985"),point(b),point(x))
                for n in (1,2,8):
                    w=point(str((2*math.pi*n/float(b))**2))
                    for k,lv in ((1,one),(2,two)):
                        Z,d=spectral(k,math.sqrt(float(x)),float(b),n)
                        self.assertAlmostEqual(float(response(lv,w).pair()[0]),d,places=12)
                        if k==1:
                            self.assertAlmostEqual(float(a.pair()[0]),Z-1,places=12)

    def test_static_derivatives(self):
        beta=7.2
        for k in range(1,5):
            x,y,z=ring(k,point(".3985"),point(".078"),point("7.2"))
            E,V=dense(k,.078)
            p=np.exp(-beta*E)
            gap=E[:,None]-E[None,:]
            q=-beta*(E[:,None]+E[None,:])/2
            t=-beta*gap/2
            R=np.ones_like(t)
            ok=np.abs(t)>1e-9
            R[ok]=np.sinh(t[ok])/t[ok]
            derivative=-beta*np.dot(np.diag(V),p)
            second=beta**2*np.sum(V**2*R*np.exp(q))
            for v,u in ((x,p.sum()),(y,derivative),(z,second)):
                self.assertAlmostEqual(float(v.pair()[0]),u,places=10)

    def test_seven_site_periodic_susceptibility(self):
        h=.066
        beta=7.2
        d,b=point(".3985"),point("7.2")
        coeff=majorants(d,b,point(".078"))
        fn=dynamic(d,b,point(".004356"),coeff)
        for n in (1,3):
            z,raw=spectral(7,h,beta,n,True)
            a,b=map(float,fn(point(str((2*math.pi*n/beta)**2))).pair())
            self.assertLess(a,raw/(7*z))
            self.assertGreater(b,raw/(7*z))
        p=modes(d,point(".13862"),point(".547294"),point("1"),point(".006"),
                10**10,panels=8,mats=8)
        self.assertLess(float(p["factor"][0]),math.exp(.5865))
        self.assertGreater(float(p["factor"][1]),math.exp(.5865))
        self.assertRaises(ArithmeticError,modes,d,point(".13862"),point(".547294"),
                          point("1"),point(".006"),10**6)


class MassTests(unittest.TestCase):
    def test_direct_integral(self):
        # Strength near both edges of the actual comparison. Larger spin
        # counts use the SAME envelopes, including the common 1/a factor.
        for floor in ("100","240","800"):
            for e,E in ((".001",".025"),(".021",".023"),(".12",".14")):
                m=masses(*map(point,(floor,e,E,"1.004","1.34","1.32",".001",".99")))
                for a in (int(floor),int(floor)*5):
                    for b,w in ((1,float(e)),(1.004,float(E))):
                        for sign,phase in ((1,"cold"),(-1,"hot")):
                            z=(2+math.sqrt(1+3*w/b))/3
                            shift=(b*(z-1)**2-w)*z if sign<0 else 0
                            def f(v):
                                u=v*v
                                return math.exp(-a*(u*(b*(1-u)**2+sign*w)-shift))
                            res=quad(f,0,math.sqrt(1.34),points=[.12,.65,.89,1,1.1],
                                     epsabs=1e-13,epsrel=1e-13)[0]
                            value=2*math.sqrt(a/math.pi)*res
                            left,right=map(float,m[phase].pair())
                            self.assertLess(left,value/(1+1.5/a))
                            self.assertGreater(right,value/(1+.99*1.5/a))

    def test_log_pad(self):
        for y in (".5","1","1.02","1.10","2.5"):
            self.assertGreaterEqual(float(log_cost(point(y)).pair()[0])+1e-15,
                                    max(0,math.log(float(y))))

    def test_recorded_witnesses(self):
        results=verified(DATA)
        peaks=verified(S/"peaks9.json")
        moments=verified(S/"moments9.json")
        for case,ref in zip(results["cases"],peaks["cases"],strict=True):
            chart=Strong(moments,case["delta"])
            for tag,record in case["stations"].items():
                v=bounds(chart,ref["stations"][tag])
                if record["far"]:
                    cover=record["far"]
                    v.update(cap=point(cover["radius"]),gap=point(cover["K"]))
                    self.assertTrue(all(point(row["effective"]).lo>=v["gap"].hi
                                        for row in cover["panels"]))
                for key in ("exact","drift"):
                    settings=placement(v,key=="drift")
                    for item in record[key]["designs"]:
                        q=item["best"]
                        config=prepare(v,record["mode"],settings,point(item["tau"]),
                                       point(q["inside"]),point(q["outside"]))
                        got=trial(config,q["N"])
                        self.assertEqual(got,{k:z for k,z in q.items()
                                             if k not in ("inside","outside")})
                        self.assertTrue(got["passed"])
                        self.assertTrue(trial(config,2*q["N"])["passed"])
                        self.assertLess(q["N"],item["original_N"])
                        self.assertIsNone(trial(config,record["mode"]["N0"]-1))


class ShotTests(unittest.TestCase):
    def test_same_tail_budget_before_and_after_reallocation(self):
        from scipy.stats import binom
        from ft_tc_scaleup_bound_shots import ceiling_p,split
        base=binom.sf(50,101,.24)
        for steps in (21,23):
            for repeats in (1,3,5):
                a,b=split(steps,repeats)
                self.assertEqual(repeats*steps+a+b,202+steps)
                for n,center,target in ((repeats,True,3.5e-10),(a,False,base),(b,False,base)):
                    p=float(ceiling_p(n,center).pair()[0])
                    self.assertLessEqual(binom.sf(n//2,n,p),target*(1+1e-12))
                    self.assertGreater(binom.sf(n//2,n,p+1e-11),target)
                if repeats>1:
                    self.assertLess(float(ceiling_p(b,False).pair()[0]),.24)

    def test_callback_and_recorded_designs(self):
        from ft_tc_scaleup_bound_shots import certify, Design, estimate, parameters
        record=verified(DATA.with_name("readout.json"))
        for z in record["cases"]:
            for family in (z,*z["repeated"]):
                best=family["best"]
                n=best["N"]
                design=best["design"]
                plan=Design(**design["plan"])
                v=parameters(z["anchor"],point(design["temperature"]),point(plan.T_error))
                args=(point(plan.pad),point(design["offset"]),design["repeats"])
                self.assertIsNotNone(certify(v,z["mode"],plan,n,*args))
                self.assertIsNotNone(certify(v,z["mode"],plan,n*2,*args))
                calls=[]
                mid=float(z["anchor"]["g"][0])
                phi=math.sqrt(float(z["anchor"]["p"][0]))
                def measure(kind,t,g):
                    calls.append(kind)
                    return (-1)**len(calls)*phi if float(g)>mid else 0.
                observed=estimate(design,n,measure)
                self.assertAlmostEqual(observed["P"],phi**2,places=14)
                self.assertEqual(len(calls),202+plan.steps)
                self.assertEqual(calls.count("center"),plan.steps*design["repeats"])
                self.assertRaises(ArithmeticError,estimate,design,n-1,measure)


if __name__=="__main__":
    unittest.main()
