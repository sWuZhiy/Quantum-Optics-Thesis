"""Regression and independent checks for the broad longitudinal scan."""
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_global_report import sha
from ft_tc_upper_join import verified,box
from ft_tc_enclosure import I,scaled
from ft_tc_bridge_thermal import response
from ft_tc_scaleup_field import solve,accelerated
from ft_tc_scaleup_field_rings import levels,nodes,thermal
from ft_tc_scaleup_field_gap import Doublet
from ft_tc_scaleup_field_activation import thermal_projection
from ft_tc_scaleup_field_zero import integral,ground
from ft_tc_scaleup_field_fold import alpha,krawczyk,pt,coefficients
from ft_tc_scaleup_field_factor import derived
from ft_tc_scaleup_field_witness import Witness,ERR
from fractions import Fraction

DATA=ROOT/"results/runs/2027-01-01-ft-tc-scaleup/field"


class SpinSpectrum(unittest.TestCase):
    def test_blocks_and_sparse_gap_vs_full_matrix(self):
        z=np.diag([-1.,1.])
        x=np.array([[0.,1.],[1.,0.]])
        for n in (6,7):
            d,h=.145,.653
            def matrix(op,j):
                return np.kron(np.eye(1<<j),np.kron(op,np.eye(1<<(n-j-1))))
            Z=[np.diag(matrix(z,j)) for j in range(n)]
            H=np.diag(sum(-.2*Z[j]*Z[j-1]+d*Z[j]/2 for j in range(n)))
            H-=h/2*sum(matrix(x,j) for j in range(n))
            exact=np.linalg.eigvalsh(H)
            e,w=levels(n,d,h)
            np.testing.assert_allclose(np.sort(np.repeat(e,w)),exact,rtol=0,atol=2e-13)
            lo,_=Doublet(n).pair(h,d)
            np.testing.assert_allclose(lo[:2]-lo[0],exact[:2]-exact[0],rtol=0,atol=2e-13)
            t=np.array([0.,.17])
            p,s,g=thermal(e,w,n,t)
            ww=np.exp(-exact/.17)
            self.assertAlmostEqual(p[1],.17*np.log(ww.sum())/n,13)
            self.assertAlmostEqual(s[1],p[1]+ww@exact/ww.sum()/n,13)
            self.assertAlmostEqual(g,exact[1]-exact[0],12)

    def test_linear_variation_does_not_underflow(self):
        e=np.array([.52,.82])
        u=np.array([-.3,.2])
        w=np.array([1.,2.])
        v=thermal_projection(.0001,.52,(e,u,w))
        np.testing.assert_allclose(v,[.0001,.3,1.,0.],rtol=0,atol=1e-10)
        t=.16
        step=1e-6
        values=lambda a:thermal_projection(a,.52,(e,u,w))
        numeric=(values(t+step)-values(t-step))/(2*step)
        np.testing.assert_allclose(values(t)[2:],numeric[:2],rtol=1e-8,atol=1e-9)

    def test_two_eigenvalue_pressure_and_entropy(self):
        t=np.array([0.,.15,.32])
        def data(n):
            p=np.array([.2,.25,.30])
            s=np.array([0.,.02,.05])
            r=.5+t/4
            correction=np.log1p(r**n)/n
            return dict(T=t,n=n,x=np.array([0]),delta=".2",
                        pressure=(p+t*correction)[None,:],
                        Ts=(s+t*correction+t*t*r**(n-1)/(4*(1+r**n)))[None,:])
        out=accelerated(data(9),data(10))
        np.testing.assert_allclose(out["pressure"][0],[.2,.25,.30],rtol=0,atol=1e-13)
        np.testing.assert_allclose(out["Ts"][0],[0.,.02,.05],rtol=0,atol=1e-13)

    def test_interval_polynomial_at_zero_and_across_segments(self):
        edges=[0,.12,.45,1.4]
        x=nodes(edges,12)[:,None]
        opt=np.array([-.1,.06,.19,.65])
        f=x*(4-(x-opt)**2)+.12
        data=dict(T=np.arange(4),degree=12,panels=edges,pressure=f,Ts=x*np.ones_like(f))
        for step in (1,2):
            m,u,p,q,a=solve(data,step).T
            np.testing.assert_allclose(u,np.maximum(opt,0),atol=1e-10)
            np.testing.assert_allclose(m,[3.99,4,4,4],atol=1e-11)
            np.testing.assert_allclose(p,m*u,atol=1e-12)
            np.testing.assert_allclose(q,u,atol=1e-12)
            np.testing.assert_allclose(a,4-opt*opt,atol=1e-11)

    def test_ring_evidence_and_mesh_changes(self):
        result=verified(DATA/"scan.json")
        self.assertEqual(len(result["cases"]),28)
        a,b=result["JW"]
        for key in ("Q_peak","Q_min"):
            self.assertAlmostEqual(a[key]["Q"],b[key]["Q"],10)
        selected=[u for u in result["cases"] if .225<=float(u["label"])<=.3995]
        self.assertEqual(len(selected),14)
        for z in selected:
            for cell in (*z["accelerated"],*z["raw"][-2:],z["half_x"],z["half_T"]):
                self.assertGreater(cell["dT"],.01)
                self.assertGreater(cell["increase"],0)
                self.assertGreater(cell["dg"],0)
                self.assertTrue(cell["P_peak"]["interior"] and cell["Q_peak"]["interior"])

    def test_activated_crossover(self):
        z=verified(DATA/"activation.json")
        rows=z["thresholds"]
        self.assertLess(abs(rows[-1]["delta"]-rows[-2]["delta"]),1e-7)
        for v in z["comparisons"]:
            self.assertEqual(v["single_level_limit"]>0,v["delta"]>=.15)
            if v["delta"]==.15:
                self.assertLess(v["log10_increase"],-60)


class ThermalTopology(unittest.TestCase):
    def test_jordan_wigner_end(self):
        z=verified(DATA/"zero.json")
        self.assertEqual(z["thermal"],integral(32,128))
        self.assertEqual(ground(Fraction(58,100))[1].sign(),1)
        self.assertEqual(ground(Fraction(582,1000))[1].sign(),-1)

    def test_response_mixed_derivative(self):
        t,d=pt(".2139"),pt(".04482")
        eps=pt("1e-8")
        a=alpha(t,d)
        other=response(t,d)
        self.assertFalse((a.v-other.v).sign())
        mixed=(alpha(t,d,1,1).dd-a.dd-alpha(t,d,0,1).dd)/2
        diff=(response(t,d+eps).d-response(t,d-eps).d)/(2*eps)
        self.assertLess((diff-mixed).mag(),scaled("1e-9"))
        z=alpha(t,I(0))
        self.assertLess((z.v-alpha(t,pt("1e-12")).v).mag(),scaled("1e-18"))

    def test_contraction_and_leading_coefficients(self):
        result=verified(DATA/"fold.json")
        first=result["contraction"][0]
        self.assertEqual(krawczyk(list(map(box,first["input"])))[1],first)
        vals=coefficients(box(result["T"]),box(result["delta"]))
        self.assertTrue(vals["depth_ratio"].lo>scaled("4"))
        self.assertGreater(vals["A_D"].lo,0)
        self.assertFalse((vals["Q_over_P2"]*vals["P_over_du"]*vals["P_over_du"]
                          -vals["Q_over_du2"]).sign())

    def test_latent_heat_endpoint_signs(self):
        sec=verified(DATA/"sections.json")["cases"]
        f=verified(DATA/"factor.json")
        for z,w in zip(sec,f["cases"],strict=True):
            self.assertEqual(z["delta"],w["delta"])
            t,d,ft=box(z["T"]),pt(z["delta"]),box(z["F_T"])
            c=box(z["global_at_root"]["local"]["a6"])
            self.assertEqual(derived(t,d,ft,c)["ratio_T"].pair(),w["ratio_T"])
            self.assertEqual(box(z["Q_over_P"]).sign(),1 if d.lo>=scaled(".045") else -1)
        for v in f["brackets"].values():
            self.assertEqual([box(x["value"]).sign() for x in v["faces"]],[-1,1])

    def test_witness_temperature_cover(self):
        z=verified(DATA/"witness.json")
        f=z["first"]
        self.assertLess(box(f["exit"]["P"]).hi,box(f["entry"]["P"]).lo)
        r=Witness(DATA/"witness_nodes.json")
        for key in ("left","right","ordered"):
            rows=f[key]
            for a,b in zip(rows,rows[1:]):
                self.assertEqual(a["T"][1],b["T"][0])
        sample=f["ordered"][len(f["ordered"])//2]
        y=r.values(box(sample["T"]))[4].interval(pt(sample["trial"]))
        self.assertLess(y.hi+ERR,0)
        for name,sign in (("entry",1),("exit",-1)):
            self.assertEqual(box(z["second"][name]["derivative"]).sign(),sign)

    def test_plots(self):
        info=verified(DATA/"plot.json")
        for name,digest in info["figures"].items():
            self.assertEqual(sha(DATA/name),digest)


if __name__=="__main__":
    unittest.main()
