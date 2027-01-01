"""Independent controls for centroid, one-sided, two-temperature and slope bounds."""
from fractions import Fraction
import math
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.stats import binom

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))
from ft_tc_low_photon import density, marginal
import ft_tc_strong_size as size
import ft_tc_strong_size_bins as bins
import ft_tc_strong_size_kernel as k
import ft_tc_strong_size_mean as mean
import ft_tc_strong_size_slope as slope
from ft_tc_enclosure import I, S, ONE
from ft_tc_scale_field import point, box

RUN = ROOT/"results/runs/2027-01-01-ft-tc-strong"


class Kernel(unittest.TestCase):
    def test_centroid_lower_bound_in_a_quantum_ring(self):
        # Independent full-spectrum diagnostic. The theorem itself never
        # truncates Fock space and uses finite-spin weights at this step.
        n,t,d = 3,.17,.3985
        basis = np.arange(1<<n)
        rot = ((basis<<1)%(1<<n))|(basis>>(n-1))
        bonds = np.array([n-2*int(i^j).bit_count() for i,j in zip(basis,rot)])
        diag = np.diag(-.2*bonds+d*np.array([s.bit_count()-n/2 for s in basis]))
        X = sum(np.eye(1<<n)[basis^(1<<i)] for i in range(n))
        factor = 1/(t*(1-math.exp(-1/t)))
        for g in (0.,.55):
            def static(q):
                e = np.linalg.eigvalsh(diag+g*math.sqrt(2/n)*q*X)
                return math.sqrt(t/(2*math.pi))*np.exp(-(e+.5*q*q)/t).sum()
            def quantum(levels):
                rho,free,_ = marginal(n,d,g,t,levels)
                prob = quad(lambda q:density(rho,n,q/math.sqrt(2*n))[0]/math.sqrt(2*n),
                            -1.5,1.5)[0]
                return np.array([1,prob])*math.exp(-free/t)
            full,restricted = quantum(30)
            np.testing.assert_allclose(quantum(20),(full,restricted),rtol=1.e-8)
            bound = factor*quad(static,-10.,10.)[0]
            if g==0:
                self.assertAlmostEqual(bound/full,1.,places=9)
            else:
                self.assertGreater(full,bound)
            # |b(0)|<=r, r in unscaled q. Exact variance of a free
            # harmonic loop with its zero component removed.
            sigma = math.sqrt(.5/math.tanh(.5/t)-t)
            weight = math.erf(.7/(math.sqrt(2)*sigma))
            self.assertGreater(restricted,factor*weight*quad(static,-.8,.8)[0])
            self.assertLess(full,math.exp(.5/t)*bound/factor)

    def test_gaussian_tails_and_oscillator_constant(self):
        for x in (0,.005,.12,.35,.82,1.,1.26,2.5,4,6,9):
            ref = math.erfc(x)*math.sqrt(math.pi)/2
            self.assertGreater(k.qtail(point(str(x))).hi/S,ref)
        for t in (.09,.125,.16):
            ref = 2*t*math.sinh(.5/t)
            self.assertAlmostEqual(k.quantum(point(str(t))).hi/S,ref)
        with self.assertRaises(ArithmeticError):
            k.quantum(point(".08"))

    def test_shifted_well_enclosures(self):
        # Direct integration of a trial potential with an independent
        # quadratic far region. Probe both a base size and larger sizes.
        e,E,f,U,chi = map(point,(".014",".021",".052","1.4","1.16"))
        z = (2+math.sqrt(1+3*.018/1.08))/3
        self.assertLess(1.005,z)
        self.assertGreater(1.011,z)
        shifted = box(["1.005","1.011"])
        a = 750*ONE
        for kind,edge in (("normal",.003),("left",.962),("right",1.046)):
            boundary = point(str(edge))
            high = kind=="right"
            if kind=="normal":
                bad = k.normal_tail(a,boundary,e,f,U)
                saddle = I(0)
                minimum = 0.
            else:
                bad = k.ordered_tail(a,boundary,e,E,f,shifted,U,high)
                saddle = shifted
                minimum = 1.08*z*(1-z)**2-.018*z
            good = k.good_mass(a,boundary,chi,E,saddle,U,high)
            for A in (750,1000,1600):
                def value(y):
                    u = y*y
                    field = .018 if kind=="normal" else -.018
                    v = u*(1.08*(1-u)**2+field) if u<=1.4 else .052*u
                    return math.sqrt(A)*math.exp(-A*(v-minimum))
                cut = math.sqrt(edge)
                def part(l,r):
                    return quad(value,l,r,points=[v for v in (1,math.sqrt(1.4)) if l<v<r])[0]
                left,right = part(0,cut),part(cut,3)
                actual_bad,actual_good = (left,right) if kind=="left" else (right,left)
                self.assertLessEqual(actual_bad,bad.hi/S)
                self.assertGreaterEqual(actual_good,good.lo/S)

    def test_two_temperature_normalization(self):
        # Tilt occurs on either side. The capping of exponentials is only
        # used for upper bounds; this check uses direct quadrature.
        interval = mean.uniform_mass(point(".02"),point("1.2"),point("1.35"),point(".025"))
        for A in (2000,4000):
            for tilt in (-.005,.006):
                z = (2+math.sqrt(1-3*tilt/1.12))/3
                low = min(0,z*(1.12*(z-1)**2+tilt))
                def dens(y):
                    u = y*y
                    v = u*(1.12*(u-1)**2+tilt) if u<1.35 else u*.025
                    return math.exp(-A*(v-low))
                area = 2*math.sqrt(A)*quad(dens,0,2,points=(.1,.9,1.,1.1))[0]
                self.assertLess(interval.lo/S,area)
                self.assertGreater(interval.hi/S,area)
        self.assertIsNone(mean.uniform_mass(point(".02"),ONE,point("1.25"),point("-.02")))


class Records(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sizes,cls.bins,cls.means,cls.joint,cls.peaks,cls.link = (
            size.verified(RUN/(name+".json")) for name in
            ("size","size_bins","size_mean","size_slope","peaks9","join9"))

    def test_complete_inputs_and_offsets(self):
        self.assertTrue(self.link["passed"])
        self.assertEqual([v["delta"] for v in self.link["cases"]],["0.3985","0.3995"])
        self.assertEqual(len(self.sizes["cases"]),12)
        for row in self.sizes["cases"]:
            for spec in row["targets"].values():
                if "original" in spec:
                    for key in ("original","paired"):
                        self.assertLess(spec[key]["N"],spec[key]["previous"])
                for k0,q in spec.items():
                    self.assertTrue(size.passed(q["tails"],size.SIDE_LIMIT))
                    if k0=="paired":
                        continue
                    self.assertTrue(size.passed(q["center"],size.CENTER_LIMIT))
                    self.assertLess(Fraction(q["radius"])+Fraction(q["design"]["plan"]["g_error"]),
                                    Fraction(q["design"]["offset"]))
        for v in self.sizes["families"].values():
            self.assertAlmostEqual(float(v["median_failure"]),binom.sf(50,101,.24),places=17)
            self.assertLess(float(v["any_failure"]),1.e-6)

    def test_counts_and_size_monotonicity(self):
        for group in self.bins["groups"]:
            for name,options in group["comparisons"].items():
                for ratio,v in options.items():
                    m,k,r = v["hit_count"],v["threshold"],int(ratio)
                    self.assertAlmostEqual(float(v["false"]),8*binom.sf(k-1,m,.5))
                    miss = binom.cdf(k-1,m,r/(1+r))
                    miss += binom.cdf(m-1,v["cap_per_station"],float(v["minimum"]))
                    self.assertLess(8*miss,float(v["miss"]))
                    for z in group["stations"]:
                        row = z[name]
                        env = row["envelope"]
                        self.assertGreater(float(row["vmin"]),float(row["pmax"]))
                        self.assertGreater(float(env["gamma"][0])-float(env["A"][1])*float(env["D"][1]),
                                           float(row["vmin"]))
                        self.assertGreaterEqual(float(row["options"][ratio]["ratio_lower"]),r)
                        bound = bins.floor(row,r,v["common"])
                        self.assertGreaterEqual(Fraction(bound["minimum"]),Fraction(v["minimum"]))

    def test_exact_means_and_refinement(self):
        for case,peak in zip(self.means["cases"],self.peaks["cases"],strict=True):
            for tag,data in case["stations"].items():
                for z in data.values():
                    best = z["best"]
                    self.assertLessEqual(best["N"],z["coarse"]["N"])
                    self.assertEqual(best["N"],max(best["N_floor"],*best["component_N"]))
                    for x,y in (("Y","P"),("Q","Q")):
                        interval = box(best[x])/box(peak["stations"][tag][y])-1
                        self.assertLess(interval.mag(),S//20)
                    self.assertGreater(float(best["s"]),0.)
                    self.assertLess(float(best["s_in"]),float(best["tau"]))

    def test_adversarial_center_and_slope(self):
        for group in self.joint["groups"]:
            self.assertLess(float(group["any_failure"]),1.e-6)
            self.assertTrue(all(float(m)>0 for row in group["margins"].values() for m in row))
            anchors = next(z["stations"] for z in self.peaks["cases"] if z["delta"]==group["delta"])
            total = 0
            for tag,row in group["stations"].items():
                spec = row["design"]
                t = Fraction(spec["center"]["temperature"])
                n = group["common_N"]
                dt = Fraction(spec["half_step"])
                self.assertNotIn("g",spec["center"])
                reference = {t:Fraction(anchors[tag]["g"][0])}
                for sign,w in zip((-1,1),row["endpoints"],strict=True):
                    reference[t+sign*dt]=Fraction(w["bounds"]["g"][1])
                for direction in (-1,1):
                    calls = []
                    def mock(which,temp,g):
                        calls.append((which,temp,g))
                        true = reference[temp]
                        if which=="side":
                            return .021 if g>true else .001
                        plan = spec["endpoint"] if which=="slope" else spec["center"]["plan"]
                        return -.04 if g>true+direction*Fraction(plan["pad"]) else .001
                    report = slope.estimate(spec,n,mock)
                    self.assertEqual(len(calls),row["shots"])
                    self.assertTrue(report["g_pair"][0]<reference[t]<report["g_pair"][1])
                    self.assertAlmostEqual(report["P"],.021**2-.001**2)
                    for sign,g in zip((-1,1),report["endpoints"],strict=True):
                        self.assertLessEqual(abs(g-reference[t+sign*dt]),Fraction(row["g_endpoint_radius"]))
                total += row["shots"]
            self.assertEqual(total,group["shots"])


if __name__=="__main__":
    unittest.main()
