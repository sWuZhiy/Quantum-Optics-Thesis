"""Checks of non-Gaussian instantaneous quadrature corrections."""
import itertools
from pathlib import Path
import sys
import unittest
import numpy as np
from scipy.special import eval_hermitenorm, roots_hermitenorm
from scipy.integrate import quad

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_descent_bias import (hermite,gaussian,kernels,eigenblocks,tails,both,
                                fock,DELTA)
from ft_tc_descent_bias_profiles import OUTPUT
from ft_tc_descent_bias_readout import Centroid,FILE,verified


class FiniteBias(unittest.TestCase):
    def test_quadrature_tail(self):
        b = np.array([-.1,.05,.02,-.03,.0002])
        n = 3
        def pdf(z):
            correction = (b[0]+b[1]*eval_hermitenorm(2,z)+b[3]*eval_hermitenorm(4,z)
                          +b[4]*eval_hermitenorm(6,z))/n+b[2]*eval_hermitenorm(3,z)/np.sqrt(n)
            return np.exp(-z*z/2)*(1+correction)/np.sqrt(2*np.pi)
        ref = quad(pdf,-1.,14.)[0]+quad(pdf,-14.,-3.)[0]
        self.assertAlmostEqual(ref,both(.2,.1,.1,b,n),places=12)
        self.assertAlmostEqual(1+b[0]/n,both(.2,.1,0,b,n),places=12)
        self.assertAlmostEqual(quad(pdf,.45,14.)[0],tails(.45,b,n),places=12)

    def test_shift_contractions(self):
        # Integrate the unsubtracted O(epsilon^2) polynomials in a 3-slice bridge
        # by a product of two independent Gauss-Hermite rules, no FFT contractions.
        n,m,beta = 4,3,5.
        k = kernels(eigenblocks(n,DELTA,.23),beta,m)
        _,cov,_ = gaussian(k[0],n,beta,.48)
        expected = hermite(k,n,beta,cov)
        x,w = roots_hermitenorm(8)
        bridge = np.array([[2.,-1.,-1.],[0.,1.,-1.]])
        bridge /= np.linalg.norm(bridge,axis=1,keepdims=True)
        result = np.zeros_like(expected)
        f2,f3,f4 = k
        for i,j in itertools.product(range(len(x)),repeat=2):
            z = np.sqrt(cov[1])*(np.array([x[i],x[j]])@bridge)
            v = z[0]/np.sqrt(2*cov[1]/3)
            t3 = t4 = 0.
            for a,b,c in itertools.product(range(m),repeat=3):
                t3 += z[a]*z[b]*z[c]*f3[(b-a)%m,(c-a)%m]
                for d in range(m):
                    p,q,r = sorted([(b-a)%m,(c-a)%m,(d-a)%m])
                    connected = (f4[q][p,r-q]-f2[p]*f2[r-q]-f2[q]*f2[r-p]-f2[r]*f2[q-p])
                    t4 += z[a]*z[b]*z[c]*z[d]*connected
            cubic = -(beta/m)**3*t3/(6*n)
            second = (beta/m)**4*t4/(24*n)+.5*cubic**2
            terms = [second,second*eval_hermitenorm(2,v)/2,cubic*eval_hermitenorm(3,v)/6,
                     second*eval_hermitenorm(4,v)/24,second*eval_hermitenorm(6,v)/720]
            result += w[i]*w[j]/(2*np.pi)*np.array(terms)
        np.testing.assert_allclose(result,expected,rtol=2e-10,atol=2e-13)
        self.assertGreater(abs(expected[2]),1.e-4)

    def test_fock_and_pair(self):
        doc = verified(OUTPUT/"fock.json")
        self.assertEqual(len(doc["rows"]),8)
        self.assertEqual(len(doc["pairs"]),4)
        for r in doc["rows"]:
            self.assertLess(r["cut"],1.e-8)
            self.assertLess(r["refinement"],1.e-8)
            self.assertLess(abs(r["corrected"]),abs(r["gaussian"]))
        self.assertEqual(sum(abs(v["corrected"])>abs(v["gaussian"])
                             for v in doc["pairs"]),1)
        r = doc["rows"][0]
        direct = fock(r["n"],DELTA,r["T"],r["g"],18)
        self.assertAlmostEqual(direct["median"],r["fock"][-1]["median"],places=8)

    def test_large_pair(self):
        profiles = verified(FILE)["records"]
        data = verified(OUTPUT/"readout.json")["records"]
        self.assertEqual(len(data),4)
        for g in data:
            for p in g["compare"]:
                row = p["grid"][2]
                self.assertAlmostEqual(row["ext"],2*row["high"]["increment"]-
                                       row["low"]["increment"],places=13)
                self.assertLess(row["relative"],.5)
                self.assertGreater(p["gain"][-1]["robust_radius"],1.e-3)
                self.assertLess(max(p["shift_drift"]),1.e-14)
                for z in (row["low"],row["high"]):
                    self.assertAlmostEqual(z["shift"],z["direct"],places=14)
        for spec in profiles:
            if spec["L"]!=12:
                continue
            ref = next(r for r in data if r["delta"]==spec["delta"] and r["T"]==spec["T"])
            point = ref["compare"][0]["grid"][2]
            c = Centroid(spec,point["N"],order=36)
            result = c.median(point["gate"])
            self.assertAlmostEqual(result["median"],point["low"]["median"],places=11)

    def test_windows_and_gain(self):
        from ft_tc_descent_bias_prob import thresholds,gaps
        cases = verified(OUTPUT/"prob.json")["records"]
        self.assertEqual(len(cases),6)
        v = thresholds([.01,.01],.04,.001,.05)
        np.testing.assert_allclose(v[:4],[.04/1.05,np.sqrt(.009)/.95,
                                           .04/.95,np.sqrt(.011)/1.05])
        for row in cases:
            self.assertLess(row["cut"],1.e-7)
            for j,case in enumerate(row["checks"]):
                self.assertLess(case["corrected"],case["gaussian"])
                sl = slice(8*j,8*(j+1))
                error = gaps(np.array(row["corrected"][sl]),np.array(row["fock"][sl]))
                self.assertAlmostEqual(error,case["corrected"],places=14)

    def test_smaller_pair_and_failure(self):
        doc = verified(OUTPUT/"small.json")
        early = next(r for r in doc["records"] if r["T"]==.12)
        late = next(r for r in doc["records"] if r["T"]==.165)
        self.assertLess(early["rows"][0]["ext"],0.)
        for r in (early,late):
            for row in r["checks"]:
                result = next(v for v in r["rows"] if v["N"]==row["N"])
                self.assertLess(result["relative"],.5)
                gain = row["gain"][-1]
                radius = gain["robust_radius"]/2
                self.assertGreater(radius,0.)
                for z,count in zip(gain["tests"],np.repeat(gain["half_radius"],2)):
                    a,b = z["good"]-radius,z["bad"]+radius
                    self.assertGreater(a,b)
                    self.assertLessEqual(count*np.log1p(-(np.sqrt(a)-np.sqrt(b))**2),
                                         np.log(.00125))
