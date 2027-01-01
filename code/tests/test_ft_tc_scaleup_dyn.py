"""Independent checks of dynamical spectra, nonzero modes and Wick sums."""
from itertools import product
from pathlib import Path
import math
import sys
import unittest

import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_scaleup_dyn import (determinant,mode,spectral_table,ring_states,
                              zero_field_table,evaluate)
from ft_tc_scaleup_dyn_bench import evaluate as density
from ft_tc_scaleup_dyn_wick import eigenblocks, kernels, gaussian, contractions
from ft_tc_upper_join import verified

DATA = ROOT/"results"/"runs"/"2027-01-01-ft-tc-scaleup"/"dyn"


class DynamicTests(unittest.TestCase):
    def test_independent_spins_all_modes(self):
        # At J=0, one spectral line and a 2 x 2 normal-mode matrix suffice.
        n,beta,delta,g,h,om = 5,5.41,.327,.44,.23,1.18
        levels = ring_states(n,delta,h,exchange=0.)
        table = spectral_table(levels,n,beta)
        value,gap = determinant(table,beta,g,om)
        d = math.hypot(delta,h)
        def ref(b,w):
            coupling = math.sqrt(4*g*g*w*delta**2*math.tanh(b*d/2)/d)
            s = np.linalg.eigvalsh([[w*w,coupling],[coupling,d*d]])
            def f(x):
                if x<0:
                    a = b*math.sqrt(-x)/2
                    return math.log(math.sin(a)/a)
                a = b*math.sqrt(x)/2
                return math.log(math.sinh(a)/a)
            return f(w*w)+f(d*d)-f(s[0])-f(s[1])
        eps = 1.e-5
        self.assertGreater(gap,.3)
        self.assertAlmostEqual(value[0],ref(beta,om),places=12)
        self.assertAlmostEqual(value[1],(ref(beta-eps,om)-ref(beta+eps,om))/(2*eps),places=8)
        self.assertAlmostEqual(value[2],(ref(beta,om-eps)-ref(beta,om+eps))/(2*eps*beta),places=8)

    def test_zero_field_ring_and_transfer(self):
        b,d,g = 7.2,.3985,.547
        limit = determinant(zero_field_table(d,b),b,g)[0]
        ring = determinant(spectral_table(ring_states(9,d,0.),9,b),b,g)[0]
        np.testing.assert_allclose(limit,ring,atol=1.e-10,rtol=0.)

    def test_no_double_counting_static_or_unstable_modes(self):
        table = zero_field_table(.3985,7.)
        with self.assertRaises(ValueError):
            mode(table,7.,.55,1.,0)
        with self.assertRaises(ArithmeticError):
            determinant(table,7.,2.)
        self.assertTrue(np.all(determinant(table,7.,0.)[0]==0))

    def test_dense_lehmann_and_energy_derivative(self):
        n,d,h,b,g = 4,.32,.51,6.3,.51
        v = np.zeros((1<<n,1<<n))
        diag = []
        for i in range(1<<n):
            spins = np.array([2*((i>>k)&1)-1 for k in range(n)])
            diag.append(-.2*(spins@np.roll(spins,1))+d*spins.sum()/2)
            for k in range(n):
                v[i,i^(1<<k)] = .5
        e,q = eigh(np.diag(diag)+h*v)
        p = np.exp(-b*e)
        p /= sum(p)
        gaps = e[None,:]-e[:,None]
        chi = ((p[:,None]-p[None,:])*gaps*(q.T@v@q)**2/
               (gaps**2+(2*np.pi/b)**2)).sum()/n
        blocks = ring_states(n,d,h)
        table = spectral_table(blocks,n,b)
        self.assertAlmostEqual(mode(table,b,g,1.,1)[0],8*g*g*chi/(1+(2*np.pi/b)**2),places=13)
        # Include the centroid normalization and the bare oscillator energy.
        def logdensity(beta):
            a,_,_ = density(blocks,n,beta,g,h)
            return .5*math.log(beta)-math.log1p(-math.exp(-beta))+a[:,0]
        eps = 1.e-4
        estimate = (logdensity(b-eps)-logdensity(b+eps))/(2*eps*n)
        np.testing.assert_allclose(estimate,density(blocks,n,b,g,h)[0][:,2],atol=1.e-9,rtol=0.)

    def test_saved_station_replay(self):
        for name in ("dynamic","extension"):
            doc = verified(DATA/(name+".json"))
            for section in doc["cases"].values():
                for z in section.values():
                    dt = evaluate(z["fit"],1)-evaluate(z["fit"],0)
                    self.assertAlmostEqual(dt[0],z["log_weight_shift"],places=8)
                    self.assertAlmostEqual(evaluate(z["fit_beta"],.4)[0],
                                           -evaluate(z["fit"],.4)[1],places=9)
                    self.assertLess(z["weight_factor"],1.)
        report = verified(DATA/"bench.json")
        for a in report["cases"]:
            v = a["stations"]["joint"]["estimate"]
            for k in ("center","Y","U"):
                test = abs(np.array(v["gaussian"]["relative"][k]))
                base = abs(np.array(v["static"]["relative"][k]))
                self.assertTrue(np.all(test<base))


def log_response(blocks,beta,y,length):
    """Independent series by matrix products, no moment ordering or FFT."""
    d = beta/len(y)
    z = np.zeros(5)
    for mult,e,v in blocks:
        a = np.eye(len(e))
        p = np.diag(np.exp(-d*e))
        base = [a]
        for k in range(1,5):
            base.append((base[-1]@v)*(-d/k))
        u = [a]+[0*a]*4
        for force in y:
            u = [sum((u[j]@p)@base[k-j]*force**(k-j) for j in range(k+1)) for k in range(5)]
        z += mult*np.trace(u,axis1=1,axis2=2)
    z /= z[0]
    assert abs(z[1])<1.e-10
    return np.array([z[2],z[3],z[4]-.5*z[2]**2])/length


class WickTests(unittest.TestCase):
    def test_exact_two_dimensional_hermite(self):
        # Three time slices leave two Gaussian coordinates. Four nodes in
        # each exactly integrate a degree-six polynomial, including ties.
        n,beta,g,m = 4,2.8,.4,3
        blocks = eigenblocks(n,.338,.275)
        ker = kernels(blocks,beta,m)
        logz,cov,gap = gaussian(ker[0],n,beta,g)
        a4,a33 = contractions(ker,n,beta,cov)
        y1 = np.array([1.,0.,-1.])/np.sqrt(2)
        y2 = np.array([1.,-2.,1.])/np.sqrt(6)
        values,weights = hermegauss(4)
        out = np.zeros(3)
        for i,j in product(range(4),repeat=2):
            y = math.sqrt(cov[1])*(values[i]*y1+values[j]*y2)
            q,r,s = log_response(blocks,beta,y,n)
            out += weights[i]*weights[j]/(2*np.pi)*np.array([q,s,.5*r*r])
        np.testing.assert_allclose([1/gap-1,a4,a33],out,atol=1.e-13,rtol=0.)
        self.assertAlmostEqual(logz,-math.log(gap),places=14)

    def test_free_sites_and_centered_odd_terms(self):
        def result(n,h):
            k = kernels(eigenblocks(n,.362,h,exchange=0.),5.,12)
            logz,cov,_ = gaussian(k[0],n,5.,.5)
            return logz,*contractions(k,n,5.,cov)
        np.testing.assert_allclose(result(4,.18),result(6,.18),atol=1.e-13,rtol=0.)
        self.assertLess(abs(result(5,0.)[2]),1.e-20)

    def test_corrected_small_rings_and_clock(self):
        doc = verified(DATA/"wick.json")
        self.assertLess(doc["cross_max"],1.e-6)
        for rows in doc["cases"].values():
            for case in rows.values():
                self.assertLess(abs(case["points"][0]["rows"][1]["grids"][-1]["A33"]),1.e-20)
                expected = np.subtract(*[a["L8_correction"] for a in case["points"][::-1]])
                np.testing.assert_allclose(case["contrast"],expected,atol=1.e-12,rtol=0.)
        doc = verified(DATA/"wick_bench.json")
        for z in doc["cases"]:
            self.assertLess(z["base_quadrature_change"],1.e-8)
            err = np.array(z["fine"]["exponential"]["relative"])
            self.assertLess(np.max(abs(err)),.004)

    def test_first_correction_fit(self):
        doc = verified(DATA/"next.json")
        reference = verified(DATA/"wick.json")
        for d,items in doc["cases"].items():
            for label,row in items.items():
                jump = evaluate(row["fit"],1.)-evaluate(row["fit"],0.)
                exact = reference["cases"][d][label]["contrast"]
                np.testing.assert_allclose(jump,exact,atol=6.e-5,rtol=0.)
                self.assertAlmostEqual(evaluate(row["fit_beta"],.67)[0],
                                       -evaluate(row["fit"],.67)[1],places=8)
                self.assertLess(max(row["error"]["fit"]),1.e-7)

    def test_direct_nonconstant_force(self):
        from ft_tc_scaleup_dyn_bridge import transfer,ratios,setup
        from scipy.linalg import expm
        n,d,h,b,g,m = 4,.318,.421,4.2,.514,5
        blocks = eigenblocks(n,d,h)
        table = transfer(blocks,b,m)
        y = np.array([.3,-.1,.04,-.16,-.08])
        # Direct noncommuting ordered product at the same discrete time.
        z = z0 = 0.
        for mult,e,v in blocks:
            p = np.eye(len(e))
            for x in y:
                p = p@np.diag(np.exp(-b*e/m))@expm(-b*x*v/m)
            z += mult*np.trace(p)
            z0 += mult*np.exp(-b*e).sum()
        self.assertAlmostEqual(ratios(table,b,y[None,:])[0],z/z0,places=13)
        _,scale,cost,_ = setup(n,d,b,g,h,m)
        a = np.arange(1,m,dtype=float)/m
        force = a@scale
        self.assertAlmostEqual(force.sum(),0.,places=14)
        eps = .001
        vals = ratios(table,b,np.stack((eps*force,-eps*force)))
        self.assertAlmostEqual(np.log(vals).mean()/eps**2,(a*a)@cost,places=7)

    def test_bridge_seed_hashes_and_pairs(self):
        import json
        from ft_tc_global_report import sha
        from ft_tc_scaleup_dyn_bridge import SEED,REPS,summary
        record = json.loads((DATA/"bridge.json").read_bytes())
        self.assertEqual(record["seed"],SEED)
        for key,value in record["hashes"].items():
            self.assertEqual(sha(ROOT/key),value)
        seed = SEED
        for z in record["cases"]:
            for row in z["grids"]:
                self.assertEqual(seed,row["seed"])
                seed += REPS
                means = summary(np.array(row["weights"]))
                for k in ("contrast","replicate_se"):
                    self.assertAlmostEqual(means[k],row["full"][k],places=14)
                self.assertGreater(row["min_weight"],0.)

    def test_fourier_parity_rotation_and_gaussian_alias(self):
        from ft_tc_scaleup_dyn_fourier import sources,trace,geometry
        from scipy.linalg import expm
        n,levels,delta,g,beta,k = 3,5,.31,.52,2.8,1.73
        v = np.zeros((1<<n,1<<n))
        diag = []
        for i in range(1<<n):
            spins = np.array([2*((i>>j)&1)-1 for j in range(n)])
            diag.append(-.2*(spins@np.roll(spins,1))+delta*spins.sum()/2)
            for j in range(n):
                v[i,i^(1<<j)] = .5
        a = np.diag(np.sqrt(np.arange(1,levels)),1)
        h = np.kron(np.eye(levels),np.diag(diag))+np.kron(a.T@a,np.eye(len(diag)))
        h += (2*g/np.sqrt(n))*np.kron(a+a.T,v)
        op = -beta*h-1j*k*np.sqrt(8/n)*g*np.kron(np.eye(levels),v)
        ref = np.trace(expm(op))
        got = trace(sources(n,delta,beta,g,levels),k)
        self.assertAlmostEqual(abs(got/ref-1),0.,places=12)
        geom = geometry(beta,g,n,.42)
        freq = geom["dk"]*np.arange(1,geom["last"]+1)
        q,b = geom["q"],geom["limit"]
        reconstructed = (1+2*sum(np.exp(-freq**2/(2*beta))*np.cos(freq*b)*np.cos(freq*q)))
        direct = np.sqrt(beta/(2*np.pi))*np.exp(-beta*(q+np.array([b,-b]))**2/2).mean()
        self.assertAlmostEqual(reconstructed/geom["period"],direct,places=14)

    def test_nonperturbative_path_and_fourier_checks(self):
        import json
        from ft_tc_scaleup_dyn_wick import extrapolate
        doc = verified(DATA/"fourier.json")
        paths = json.loads((DATA/"bridge.json").read_bytes())["cases"]
        for z in doc["cases"]:
            self.assertLess(z["cut_drift"],1.e-8)
            self.assertAlmostEqual(z["beyond_gaussian"]+z["gaussian"],
                                   z["cuts"][-1]["contrast"],places=13)
            if z["label"]!="joint":
                continue
            cells = next(p["grids"] for p in paths if
                         (p["delta"],p["N"])==(z["delta"],z["N"]))
            estimate = extrapolate(*(v["full"]["contrast"] for v in cells))
            se = np.linalg.norm([a*v["full"]["replicate_se"]
                                 for a,v in zip((1,-20,64),cells,strict=True)])/45
            self.assertLess(abs(estimate-z["beyond_gaussian"]),2*se)


if __name__=="__main__":
    unittest.main()
