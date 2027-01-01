"""Checks of the low-field chart, equilibrium thermometer and finite spectra."""
import math
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import expm

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_enclosure import S
from ft_tc_scale_field import box, point
from ft_tc_strong_chart import Strong, contact, remainder
from ft_tc_strong_discrimination import lower_mean, rounded_test
from ft_tc_strong_join import link
from ft_tc_strong_moments import spectrum, load
from ft_tc_strong_peaks import transition
from ft_tc_strong_signal import overlap, station
from ft_tc_strong_thermometry import necessary
from ft_tc_strong_trace import matrix, advance
from ft_tc_upper_join import verified

DATA=ROOT/"results"/"runs"/"2027-01-01-ft-tc-strong"


class StrongChartTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=verified(DATA/"moments9.json")
        cls.c=Strong(cls.data)
        cls.result=verified(DATA/"peaks9.json")["cases"][0]

    def test_closed_paths_against_dense_matrix(self):
        n=5
        rows,diag=matrix(n,4,"0.3985")
        v=[0]*(len(rows)+1)
        for i,_ in diag:
            v[i]=1
        a=np.zeros((2**n,2**n),dtype=object)
        for i in range(2**n):
            z=[2*((i>>j)&1)-1 for j in range(n)]
            a[i,i]=800*sum(z[j-1]*z[j] for j in range(n))-797*sum(z)
            for j in range(n):
                a[i,i^(1<<j)]=2000
        b=np.eye(len(a),dtype=object)
        for r in range(1,9):
            b=a@b
            v=advance(v,rows)
            total=sum(m*sum(v[i:i+5]) for i,m in diag)
            self.assertEqual(np.trace(b),total,r)

    def test_contact_direct(self):
        for j in ("0",".8","1.6"):
            a,b,h=1.1985,9.1,.39
            ham=np.diag([0.,a,a,2*a-float(j)])
            for i in range(4):
                for bit in (1,2):
                    ham[i,i^bit]=-h/2
            z=contact(point("9.1"),point("1.1985"),point(".39"),point(j))
            self.assertAlmostEqual(z.lo/S,np.trace(expm(-b*ham)),places=11)

    def test_susceptibility_and_eighteenth_order_off_grid(self):
        c=self.c
        tables={n:load(DATA/"worker"/f"3985-{n}"/"trace.json",c.label,n,9) for n in (10,11)}
        t=point(".128279")
        direct=spectrum(t.inv(),c.d,tables,9)
        for u,v in zip(c.at(t).a,direct,strict=True):
            self.assertEqual((u[0]-v).sign(),0)
        self.assertRaises(ArithmeticError,remainder,9,point(".16"),0,point(".4"))

    def test_peak_and_arc(self):
        r,c=self.result,self.c
        self.assertEqual(transition(c).pair(),r["T_plus"])
        a,b=c.arc(point(".12")),c.arc(point(".1453"))
        self.assertGreater(a["Pt"].lo,0)
        self.assertLess(b["Qt"].hi,0)
        z=r["stations"]["joint"]
        self.assertGreater(box(z["fraction"]).lo,point(".89").hi)
        self.assertLess(box(z["fraction"]).hi,point(".90").lo)

    def test_join_requires_cold_exclusion_and_outside_threshold(self):
        w=verified(DATA/"window.json")["sections"][0]
        u=verified(DATA/"trade9.json")["cases"][0]
        y=verified(DATA/"cold.json")["cases"][0]
        cold=dict(y,values=dict(y["values"],P=["0","1"]))
        self.assertRaises(ArithmeticError,link,self.c,self.result,w,cold,u)
        self.assertRaises(ArithmeticError,link,self.c,self.result,dict(w,shift_slope=".003"),y,u)

    def test_conditioned_low_temperature_coefficients(self):
        from ft_tc_strong_conditioned import spectrum as conditioned
        tables={n:load(DATA/"worker"/f"3985-{n}"/"trace.json","0.3985",n,min(10,n-1))
                for n in (9,10,11,12)}
        beta=point("17")
        y=conditioned(beta,self.c.d,tables,10)
        direct=spectrum(beta,self.c.d,tables,10)
        self.assertTrue(all(not (a-b).sign() for a,b in zip(y,direct,strict=True)))
        self.assertGreater(direct[-1].hi-direct[-1].lo,S)
        self.assertLess(y[-1].hi-y[-1].lo,S//10**14)

    def test_manifest_and_worker_sources(self):
        from ft_tc_strong_audit import run
        z=run(DATA)
        self.assertEqual(len(z["nodes"]),9)
        self.assertEqual(len(z["worker_inputs"]),13)
        self.assertIn("code/src/ft_tc_strong_dispatch.py",z["hashes"])

    def test_orders_and_strips(self):
        for k in (9,10):
            data=verified(DATA/f"join{k}.json")
            for case in data["cases"]:
                first,center,last=case["examples"]
                self.assertGreater(box(first["T"]).lo,box(last["T"]).hi)
                self.assertGreater(box(last["T_exit"]).lo,box(first["T_exit"]).hi)
                self.assertGreater(box(center["T_exit"]).lo,point(".36").hi)
        gain=verified(DATA/"trade10.json")["dg_width_gain"]
        self.assertGreater(gain,1)

    def test_heat_from_sampled_coexistence_slope(self):
        # Drop all three inserted stations before interpolating. No heat
        # samples enter the fit. This checks consistency, not error bounds.
        from scipy.interpolate import CubicSpline
        curves=verified(DATA/"curves.json")
        for row in curves["rows"]:
            order=10 if row["delta"]=="0.3985" else 9
            cases=verified(DATA/f"peaks{order}.json")["cases"]
            stations=next(a["stations"] for a in cases if a["delta"]==row["delta"])
            def middle(v):
                return sum(map(float,v))/2
            points=np.array([[middle(x) for x in r[:3]] for r in row["first"]])
            times=np.linspace(points[0,0],points[-1,0],193)
            i=np.abs(points[:,0,None]-times).argmin(axis=0)
            t,g,p=points[i].T
            np.testing.assert_allclose(t,times,rtol=0,atol=1e-14)
            for stride in (2,1):
                line=CubicSpline(t[::stride],g[::stride])
                jump=CubicSpline(t[::stride],p[::stride])
                for z in stations.values():
                    temp=middle(z["T"])
                    q=-2*temp*jump(temp)*line(temp,1)/line(temp)
                    self.assertLess(abs(q/middle(z["Q"])-1),1e-5)


class EquilibriumTests(unittest.TestCase):
    def test_ordered_source_by_product_of_exponentials(self):
        # A nonconstant force, hence mu+ and mu- are genuinely different.
        n=40
        a=np.diag(np.sqrt(np.arange(1,n)),1)
        h=a.T@a
        segments=[(1.75,.24),(.32,-.38),(.9,.11)]
        beta=sum(dt for dt,_ in segments)
        nb=1/math.expm1(beta)
        state=np.eye(n)
        u=v=t=0.
        for dt,r in segments:
            state=expm(-dt*(h+r*(a+a.T)))@state
            u-=r*(1+nb)*(math.exp(-t)-math.exp(-t-dt))
            v-=r*nb*(math.exp(t+dt)-math.exp(t))
            t+=dt
        state/=np.trace(state)
        self.assertGreater(abs(u-v),.01)
        self.assertAlmostEqual(np.trace(state@a.T),u,places=11)
        self.assertAlmostEqual(np.trace(state@a),v,places=11)
        self.assertAlmostEqual(np.trace(state@h),nb+u*v,places=11)
        self.assertAlmostEqual(np.trace(state@(h@h-h)),2*nb*nb+4*nb*u*v+(u*v)**2,places=11)
        self.assertAlmostEqual(-np.trace(state@(a-a.T)@(a-a.T))/2,.5+nb-(u-v)**2/2,places=11)

    def test_classical_fidelity_and_hellinger(self):
        a=overlap(np.array([[.4,.6],[.6,.4]]))
        self.assertAlmostEqual(a["pe"],.4)
        self.assertAlmostEqual(a["cost"],-.5*math.log(.96))
        self.assertLess(a["necessary"],a["sufficient"])

    def test_controlled_small_spectrum(self):
        r=station(6,"0.3985","joint")
        self.assertLess(r["max_trace_distance"],1e-6)
        y=r["fine"]["matches"]["Y"]
        self.assertGreater(y["U_ratio"],10)
        self.assertAlmostEqual(y["halving"][0],.5,places=3)
        self.assertLess(y["field_tv"],y["total"]["tv"])

    def test_calibrated_mean_obstructions(self):
        p=verified(DATA/"peaks9.json")
        q=verified(DATA/"thermometry.json")
        d=verified(DATA/"discrimination.json")
        for a,b,c in zip(p["cases"],q["cases"],d["cases"],strict=True):
            for k,z in a["stations"].items():
                v=b["stations"][k]
                w=c["stations"][k]
                t,g,p0=(box(z[j]) for j in ("T","g","P"))
                tau=point(v["tau"])
                self.assertEqual(rounded_test(t,tau,v),w["threshold"])
                out=lower_mean(t,g,p0,tau,point(v["J_per_site_max"]))
                self.assertEqual(out,w["necessary_means"])
                self.assertLess(point(out["last_site"]).hi,point(out["target"]).lo)
                self.assertGreater(out["min_N"],10**5)
                self.assertLess(v["min_N_times_m"],v["mean_N"])
                self.assertLess(v["sufficient_N"],v["mean_N"])

    def test_bad_temperature_window(self):
        args=list(map(point,(".1",".00001",".01",".11")))
        self.assertRaises(ArithmeticError,necessary,*args)


if __name__=="__main__":
    unittest.main()
