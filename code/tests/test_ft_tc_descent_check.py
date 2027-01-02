"""Thermal product, Matsubara response and finite-size event comparisons."""
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import roots_legendre

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_descent_check import (BASE,bridge,draw,eigenblocks,sample,verified)
from ft_tc_descent_check_mix import normal_tv
from ft_tc_descent_check_modes import high,triples
from ft_tc_descent_check_space import base,traces,zero
from ft_tc_descent_check_gauss import dispersion
from ft_tc_descent_check_bound import transfer,estimate,inputs,settings
from ft_tc_descent_check_event import Reference,events,edge


def full(length,d,h):
    x = np.array([[0.,1.],[1.,0.]])
    z = np.diag([1.,-1.])
    def site(local,i):
        return np.kron(np.kron(np.eye(2**i),local),np.eye(2**(length-i-1)))
    v = sum(site(x,i) for i in range(length))/2
    zz = [site(z,i) for i in range(length)]
    return -.2*sum(s@zz[i-1] for i,s in enumerate(zz))+d*sum(zz)/2+h*v,v


class ProductCheck(unittest.TestCase):
    def test_both_signs_direct_spin_basis(self):
        # At deliberately *small* N the difference beyond fourth order is visible.
        length,m,n,d,t,g,h = 4,7,9,.38,.2,.54,.19
        beta = 1/t
        state = bridge(length,d,t,g,h,m)
        z = draw(m,2,1234)
        values,err = sample(state,beta,n,length,z,direct=True)
        self.assertLess(err,3e-12)
        H,V = full(length,d,h)
        step = expm(-beta/m*H)
        norm = np.trace(expm(-beta*H))
        q = (z*z)@state[2]
        for j,fields in enumerate(z@state[1]/np.sqrt(n)):
            for i,sign in enumerate((1,-1)):
                prod = np.eye(len(H))
                for x in fields:
                    prod = prod@step@expm(-sign*beta*x*V/m)
                raw = np.trace(prod)/norm
                exact = np.expm1((n/length)*np.log(raw)-q[j])
                self.assertAlmostEqual(values[i,j],exact,places=11)
        self.assertGreater(np.max(abs(values)),1e-4)

    def test_matsubara_triangle(self):
        # Integrate all ordered times in the original basis. No energy denominators.
        l,d,h,beta = 3,.38,.26,6.
        H,V = full(l,d,h)
        x,w = roots_legendre(24)
        u,v = np.meshgrid(.5*(x+1),.5*(x+1))
        a,b = u*v,u
        def propagator(t):
            eig,S = np.linalg.eigh(H)
            return (S*np.exp(-beta*t[...,None,None]*eig))@S.T
        product = propagator(1-b)@V@propagator(b-a)@V@propagator(a)@V
        weight = np.trace(product,axis1=2,axis2=3)/np.trace(expm(-beta*H))
        measure = np.outer(w,w)*u/4
        chi,tri = triples(beta,eigenblocks(l,d,h),8,l)
        np.testing.assert_allclose(chi,dispersion(l,d,1/beta,h,8),atol=1e-13)
        for p,q in ((1,1),(1,2),(2,3)):
            phi = np.cos(2*np.pi*(p*a+q*b))+np.cos(2*np.pi*(p*b+q*a))
            self.assertAlmostEqual(np.sum(measure*weight*phi),tri[p-1,q-1],places=11)
        self.assertAlmostEqual(tri[1,2],tri[2,1],places=13)
        self.assertLess(high(beta,.54,l,d,40),high(beta,.54,l,d,20)/100)

    def test_spatial_moments(self):
        for n in (2,4,5,6):
            d,t = .38,.12
            h = .24
            H,_ = full(n,d,h)
            z = np.exp(-(np.linalg.eigvalsh(H)+n*(.2+d/2))/t).sum()
            self.assertAlmostEqual(z,traces(base(n,d),t,h),places=11)
            self.assertGreaterEqual(traces(base(n,d),t,0.)+1e-12,zero(d,t)**n)

    def test_tv_formula(self):
        def tv(r):
            f = lambda z:abs(np.exp(-z*z/2)-np.exp(-z*z/(2*r))/np.sqrt(r))
            return quad(f,0.,12.,epsabs=1e-12,epsrel=1e-12)[0]/np.sqrt(2*np.pi)
        x = np.array([.7,1.,1.2,2.])
        np.testing.assert_allclose(normal_tv(x),[tv(r) for r in x],atol=2e-11)

    def test_replicas_and_analytic_inputs(self):
        for key in ("point","mix","modes","space","gauss","bound","anchor","event",
                    "calibrated","audit","offset"):
            audit = verified(BASE/(key+".json"))
            self.assertTrue(audit["passed"])
        point = verified(BASE/"point.json")["records"]
        self.assertTrue(all(r["direct_check"]<1.e-7 for r in point))
        mix = verified(BASE/"mix.json")["records"]
        self.assertEqual(len(mix),39)
        self.assertTrue(all(r["full"]["combined"]<r["budget"] for r in mix))
        for r in verified(BASE/"modes.json")["records"]:
            self.assertLess(r["A33"]["total"],.0021)
            self.assertLess(max(v["error"] for v in r["checks"]),2e-8)

    def test_continuous_comparison(self):
        fetch = inputs()
        for row,n,budget in settings():
            d = estimate(row,n,*fetch(row))
            self.assertLess(d["total"],budget)
            self.assertGreater(d["spin"]["radius"],np.sqrt(d["S"]/n))
        row = next(v for v,n,_ in settings() if n==850000 and v["T"]==.12)
        ref = Reference(row,850000)
        gate = np.sqrt(row["P0"])*.5
        err = .00045
        self.assertLess(ref.error,1.e-8)
        for sign in (-1,1):
            c = edge(ref,gate,.001,sign,err)
            a,b = events(ref,np.sqrt(c),gate,sign,.001)
            self.assertAlmostEqual((a-b)/2,err,places=12)

    def test_calibrated_decisions(self):
        doc = verified(BASE/"calibrated.json")
        rows = doc["records"]
        ctrl = next(z for z in rows if z["N"]==700000)
        early = ctrl["pair"][0]
        self.assertLess(early["settings"][0]["contrast"][1],0.)
        self.assertGreater(early["E"][0],0.)
        for row in rows:
            for j,cost in enumerate(row["cost"]):
                if cost is None:
                    continue
                total = 0
                for t in row["pair"]:
                    case = t["settings"][j]
                    self.assertGreater(case["margin"],0.)
                    for v in case["windows"]:
                        total += v["shots"]
                        for z in v["tests"]:
                            a,b = z["good"]-v["error"],z["bad"]+v["error"]
                            self.assertGreater(a,b)
                            self.assertLessEqual(v["shots"]*np.log1p(-(np.sqrt(a)-np.sqrt(b))**2),
                                                 np.log(.00125))
                self.assertEqual(total,cost)

    def test_offset_identity_and_endpoints(self):
        audit = verified(BASE/"audit.json")
        self.assertGreater(min(r["slack"] for r in audit["disks"]),0.)
        for r in verified(BASE/"offset.json")["records"]:
            n,k = r["N"],r["K"]
            for field in ("full","gaussian"):
                x,y = (np.array(u[field]) for u in r["sizes"])
                self.assertLess(x[0],x[1])
                np.testing.assert_allclose((k*y-n*x[::-1])/(k-n)-r["P0"],r[field],atol=1e-14)
            ref = np.subtract(r["full"],r["gaussian"][::-1])
            np.testing.assert_allclose(ref,r["vs_finite"],atol=1e-14)
            if n==850000 and k==1700000 and r["T"]==.12:
                self.assertLess(max(abs(ref)),1.43e-5)
                self.assertGreater(r["full"][0],0.)
            if n==700000 and r["T"]==.12:
                self.assertLess(r["full"][1],0.)
                self.assertLess(r["gaussian"][1],0.)

    def test_transfer_comparison_on_a_continuous_step(self):
        # Piecewise constant imaginary-time field, each half evolved exactly.
        # Compare n=8 with L=6, keeping the same pressure normalization.
        space = next(v for v in verified(BASE/"space.json")["records"]
                     if v["delta"]==.38 and v["T"]==.12)
        h,d,t = .3,.38,.12
        amplitude = .004
        def log_pressure(length,amp):
            blocks = eigenblocks(length,d,h)
            z = 0.
            for m,e,v in blocks:
                sign = [expm(-.5/t*(np.diag(e)+s*amp*v)) for s in (-1,1)]
                z += m*np.trace(sign[0]@sign[1])
            return np.log(z)/length
        delta = [log_pressure(l,amplitude)-log_pressure(l,0.) for l in (6,8)]
        change = abs(delta[1]-delta[0])
        bound = transfer(space,8,s=8*amplitude**2,length=6)["a"]
        self.assertGreater(change,1e-13)
        self.assertLess(change,bound*amplitude**2)
        chi = [dispersion(l,d,t,h,6) for l in (6,8)]
        limit = transfer(space,8,s=0.,length=6)["a"]
        self.assertLess(max(abs(chi[1]-chi[0]))/(2*t),limit)
