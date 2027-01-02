"""Independent finite-ring checks of the low-temperature spectral certificates."""
from decimal import Decimal, localcontext
from itertools import product
from pathlib import Path
import sys
import hashlib
import json
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_threshold_gas_spectrum import Orbit, F, SIZES, REF_H, REF_D, shifted, SCALE, RUN
from ft_tc_threshold_gas_zero import exact_pair, bernstein
from ft_tc_threshold_gas_peak import ln, interval, thermal, BUDGET, panel
from ft_tc_threshold_gas_turn import slope
from ft_tc_threshold_gas_wall import Doublet, diagonal
from ft_tc_threshold_gas_poles import continuum, rings
from ft_tc_threshold_gas_profile import infinite, finite
from ft_tc_threshold_gas_packet import bright
from ft_tc_threshold_gas_trace import logratio, resolved
from ft_tc_upper_join import verified


class GasTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.n = n = 6
        size = 1<<n
        h = float(REF_H)
        a = np.zeros((size,size))
        for i in range(size):
            bits = [(i>>k)&1 for k in range(n)]
            a[i,i] = .4*sum(x!=y for x,y in zip(bits,bits[1:]+bits[:1]))+float(REF_D)*sum(bits)
            for k in range(n):
                a[i,i^(1<<k)] = -h/2
        cls.matrix = a
        cls.e,cls.v = np.linalg.eigh(a)

    def test_sectors(self):
        spectrum = []
        for s in product((-1,1),repeat=2):
            block = Orbit(self.n,s)
            z = np.zeros((1<<self.n,len(block.reps)))
            for i,(j,t) in block.label.items():
                z[i,j] = t
            k = block.integer(REF_D,REF_H,F(0))
            np.testing.assert_allclose(z.T@self.matrix@z,k/SCALE,atol=1e-13)
            spectrum.extend(np.linalg.eigvalsh(block.ham(REF_D,REF_H)))
        np.testing.assert_allclose(sorted(spectrum),self.e,atol=1.e-12)

    def test_certified_rayleigh(self):
        block = Orbit(self.n)
        a = exact_pair(block,REF_D,REF_H)
        x = np.zeros_like(self.matrix)
        for i in range(len(x)):
            for j in range(self.n):
                x[i,i^(1<<j)] = .5
        v = self.v
        mu = v.T@x@v
        curvature = 2*(mu[0,1:]**2/(self.e[1:]-self.e[0])).sum()
        self.assertAlmostEqual(float(a["first"]),self.e[1],places=12)
        self.assertAlmostEqual(float(a["B"]),float(REF_H)*(mu[1,1]-mu[0,0])/2,places=12)
        self.assertAlmostEqual(float(a["fp"]),(float(REF_H)*curvature-mu[0,0])/(2*self.n),places=12)
        t = F(str(round(self.e[0]+.1,4)))
        _,vb = np.linalg.eigh(block.ham(REF_D,REF_H))
        data = shifted(block,REF_D,REF_H,t,vb[:,:1],F(".002"))
        self.assertGreater(data["margin"],0)
        with self.assertRaises(np.linalg.LinAlgError):
            shifted(block,REF_D,REF_H,t,None,F(".002"))

    def test_price_endpoint(self):
        block = Orbit(self.n)
        for h in (F(0),REF_H):
            m = (1/(4*(.8+float(REF_D))) if h==0 else
                 -self.e[0]/self.n/float(h)**2)
            for side in (-1,1):
                ok = bernstein(block,REF_D,F(str(m))+side*F(".0001"),h,h)
                self.assertEqual(ok,side>0)

    def test_logarithms(self):
        with localcontext() as context:
            context.prec = 80
            for z in ("2","1e-20",".00003578912345","7","10","1e16"):
                lo,hi = map(Decimal,ln(interval(z)).pair())
                self.assertLessEqual(lo,Decimal(z).ln())
                self.assertGreaterEqual(hi,Decimal(z).ln())
                self.assertLess(hi-lo,Decimal("1e-50"))
        self.assertLess(F(thermal()["scaled_error"]),BUDGET)

    def test_stationary_bracket(self):
        sample = dict(n=12,delta="0.148",B=".00045",gap=".522",kappa=".077")
        rec = panel(sample)
        b,l,g = .00045,.923,.522
        peak = 2*b/l/(1+np.sqrt(1+4*b/l/g))
        lo,hi = map(float,rec["T_peak"])
        self.assertTrue(lo<peak<hi)
        sample["B"] = "-.00045"
        self.assertEqual(panel(sample)["regime"],"negative throughout")

    def test_slope_and_margin(self):
        q = dict(fp=F("-.0275"),fd=F("-.01385"),h=F(".6542"),gh=F(0),
                 ghh=F("3.6"),ghd=F("-2.95"))
        a = slope(q,F("1e-7"),F("1e-6"))
        self.assertGreater(float(a["B_prime"].pair()[0]),1)
        wave = np.array([.5,.6,.8,.9])
        vec = np.r_[wave,wave[-2:0:-1]]
        threshold = [min(vec[k]+vec[(j-k)%6] for k in range(6)) for j in range(4)]
        np.testing.assert_allclose(continuum(wave),threshold)

    def test_full_pressure(self):
        t = .1
        L = .91
        gaps = self.e[1:]-self.e[0]
        field = np.linspace(-.1,.1,len(gaps))
        groups = [(gaps[k::3],field[k::3],np.ones_like(gaps[k::3])) for k in range(3)]
        normal = np.array([.9,1.,1.,2.])
        ans = resolved(t,L,groups,normal)
        y = np.exp(-gaps/t)
        value = y@field/(1+y.sum())-L*t*(np.log1p(y.sum())-np.log1p(np.exp(-normal/t).sum()))
        self.assertAlmostEqual(ans["full"],value/y[0],places=13)
        self.assertAlmostEqual(logratio(1.e-12),5.e-13,places=23)

    def test_projected_f_sum(self):
        z = bright(.148,4,1)
        self.assertLess(z["Z_sum_rule_error"],5.e-6)
        self.assertGreater(z["X"]["fraction"][0],.52)
        self.assertGreater(z["Z"]["fraction"][0],.94)

    def test_lowest_state_monotone(self):
        g = self.v[:,1]/self.v[:,0]
        g *= np.sign(g[-1]-g[0])
        for i in range(len(g)):
            for j in range(self.n):
                if (i>>j)&1==0:
                    self.assertGreater(g[i^(1<<j)],g[i])
        local = (np.arange(len(g))&1)-.5
        self.assertGreater(abs(self.v[:,1]@(local*self.v[:,0])),.01)

    def test_wall_polarization(self):
        z = diagonal(Doublet(self.n),float(REF_H),float(REF_D))
        pop = np.array([a.bit_count() for a in range(1<<self.n)])
        u = (self.v[:,1]**2-self.v[:,0]**2)@pop
        self.assertAlmostEqual(u,z["up"],places=11)
        self.assertAlmostEqual(z["gap"]+z["two_B"],z["site_energy"]+z["wall_energy"],places=11)

    def test_profile_in_full_basis(self):
        row = rings(8,.148)
        ref = finite(row)
        configs = np.arange(1<<8)
        bits = ((configs[:,None]>>np.arange(8))&1)-.5
        diag = .4*np.sum(bits!=np.roll(bits,1,axis=1),axis=1)+.148*bits.sum(axis=1)
        a = np.diag(diag)
        for k in range(8):
            a[configs,configs^(1<<k)] = -row["h"]/2
        values,vec = np.linalg.eigh(a)
        mean = np.dot(vec[:,0]**2,bits[:,0])
        q = bits-mean
        for j in (0,1):
            idx = np.argmin(abs(values-values[0]-ref["energy"][j]))
            form = []
            for r in range(1,5):
                op = np.sum(q*np.roll(q,r,axis=1),axis=1)/np.sqrt(8.)
                form.append(vec[:,idx]@(op*vec[:,0]))
            np.testing.assert_allclose(np.abs(form),np.abs(ref["f"][j]),atol=1e-10)

    def test_tangent_profile(self):
        result = infinite(.148,8,18)
        self.assertLess(result["source_error"],1e-10)
        self.assertLess(result["bond_error"],1e-10)
        self.assertTrue(.21<result["alpha"]<.23)
        self.assertEqual(result["peak"][1],3)

    def test_input_bindings(self):
        files = ("spectrum","zero","peak","turn","intensity","wall","poles","trace","packet","profile")
        if not all((RUN/(name+".json")).exists() for name in files):
            self.skipTest("optional run data")
        root = Path(__file__).resolve().parents[2]
        for key in files:
            data = json.loads((RUN/(key+".json")).read_bytes())
            self.assertTrue(data["passed"])
            self.assertEqual(data["seed"],1807 if key in ("packet","profile") else None)
            self.assertEqual(data["threads"],1)
            self.assertEqual(data["J"],"-0.2")
            self.assertTrue(data["hashes"])
            for name,digest in data["hashes"].items():
                file = (root/name).resolve()
                self.assertTrue(file.is_relative_to(root))
                self.assertEqual(hashlib.sha256(file.read_bytes()).hexdigest(),digest)

    def test_ring_records(self):
        # Replay the stored comparisons when the run has been materialized.
        if not all((RUN/name).exists() for name in ("intensity.json","poles.json")):
            self.skipTest("optional certificate data")
        data = verified(RUN/"intensity.json")
        self.assertEqual(len(data["rows"]),18)
        self.assertTrue(all(F(x["dimer_proxy"][0])>F(".04") for x in data["rows"]))
        for n in SIZES:
            x = next(y for y in data["rows"] if y["n"]==n and F(y["delta"])==REF_D)
            y = next(z for z in verified(RUN/"poles.json")["rows"] if z["n"]==n and z["delta"]==.148)
            for name in ("X","Z"):
                for j in (0,1):
                    lo,hi = map(float,x[name]["poles"][j]["fraction"])
                    self.assertTrue(lo<y["zero_momentum"][name]["fraction"][j]<hi)


if __name__=="__main__":
    unittest.main()
