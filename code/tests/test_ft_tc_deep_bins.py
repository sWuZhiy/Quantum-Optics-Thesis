"""Independent controls for the actual-quantum quadrature-window certificate."""
from math import exp, pi, sqrt
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr, roots_legendre
from scipy.stats import binom

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_deep_bins import (P_IN, V_OUT, ONE, S, point, ring_bound,
    counting, detuned_bins, profiles, integral, at_size, peak_floor)
from ft_tc_deep_bins_slice import calibration, setup, whole, nominal
from ft_tc_low_photon import density, marginal


class QuantumBinTests(unittest.TestCase):
    def test_ring_and_detector(self):
        ring_bound()
        detuned_bins(ONE+point("1e-8"))
        with self.assertRaises(ArithmeticError):
            detuned_bins(point("1.01"))

    def test_window_bounds_and_uniform_mass(self):
        n = 10**13
        env = dict(lo=point("5e-12"),hi=point("5.1e-12"),drift=point("1e-13"),
                   K=point("2e8"),gamma=point("3e-11"),F=point("1.1e-13"),gt=point("54"))
        tab = profiles(env)
        for h,c,z,peak in zip((P_IN,P_IN,V_OUT),(0.,1.,1/sqrt(3)),tab[:3],(True,True,False)):
            factor = 5.1e-12 if peak else 5.e-12
            sign = 1 if peak else -1
            fn = lambda y:exp(-n*(factor*y*y*(y*y-1)**2+sign*1.e-13*y*y))
            direct = quad(fn,c-h.lo/S,c+h.hi/S)[0]
            v = integral(z,h,n)
            if peak:
                self.assertLess(v.hi/S,direct)
            else:
                self.assertGreater(v.lo/S,direct)
        first,second = [at_size(k,env,tab) for k in (n,2*n)]
        p,q = tab[-2:]
        self.assertGreater(float(second["ratio_lower"]),
                           float(first["ratio_lower"])*exp(n*(q.lo-p.hi)/S))
        self.assertEqual(peak_floor(n,env)["N_max"],2*n)
        with self.assertRaises(ArithmeticError):
            profiles(dict(env,drift=point("1e-12")))

    def test_conditional_shots_and_binomial_tails(self):
        cert = counting(point(".000925"))
        fp = binom.sf(149,256,.5)
        fn = binom.cdf(149,256,2./3.)
        short = binom.cdf(255,400000,.00092)
        self.assertAlmostEqual(8*fp,float(cert["false_upper"]))
        self.assertLess(8*(fn+short),float(cert["miss_with_shortage_upper"]))
        with self.assertRaises(ArithmeticError):
            counting(point(".0009"))

    def test_single_temperature_entropy_and_exterior(self):
        # Manufactured coexistence parameters with a weaker far-field margin.
        vals = {k:[v,v] for k,v in dict(x=".004",P=".001",g=".5",cut=".006",
                                       Rxx="-.018",kappa="1e-8").items()}
        vals["phi"] = point(".001").sqrt().pair()
        dt,dg = point("1e-11"),point("1e-9")
        env = setup(vals,dg,dt)
        self.assertGreater(env["thermal"].lo/S,.69e-11/.125)
        self.assertLess(env["far"].hi,env["a"].lo)
        self.assertGreater(whole(env,10**9).lo,whole(env,2*10**9).hi)
        self.assertGreater(float(nominal(vals,dg)["phi"]["extra_absolute_error"]),0)
        # Uniform band: temperature affects the local rate but the exterior
        # margin already includes its own independent temperature proof.
        broad = setup(vals,dg,point("1e-6"),point(".002"))
        self.assertEqual(broad["thermal"].hi,0)
        self.assertGreater(broad["drift"].lo,env["drift"].hi)
        self.assertGreater(broad["far"].lo*1000,env["far"].hi*999)
        with self.assertRaises(ArithmeticError):
            setup(dict(vals,kappa=["1e-11"]*2),dg,dt)
        with self.assertRaises(ArithmeticError):
            calibration(point("1.03"))

    def test_small_ring_on_both_sides_of_the_measurement(self):
        # A full noncommuting spin-cavity thermal trace at a different T.
        # This is a numerical diagnostic, not part of the analytic proof.
        n,t,d,g = 3,.30,.4,.5
        lo,hi = .2,1.2  # q, not phi
        k = np.arange(1<<n)
        rot = ((k<<1)%(1<<n))|(k>>(n-1))
        bonds = np.array([n-2*int(a^b).bit_count() for a,b in zip(k,rot)])
        diag = np.diag(-.2*bonds+d*np.array([a.bit_count()-n/2 for a in k]))
        flips = sum(np.eye(1<<n)[k^(1<<i)] for i in range(n))
        def static(q):
            h = diag+g*sqrt(2/n)*q*flips
            e = np.linalg.eigvalsh(h)
            return sqrt(t/(2*pi))*np.exp(-(e+.5*q*q)/t).sum()
        def normal(q,sig):
            return ndtr((hi-q)/sig)-ndtr((lo-q)/sig)
        def measure(levels):
            rho,free,_ = marginal(n,d,g,t,levels)
            def mass(q):
                return exp(-free/t)*density(rho,n,q/sqrt(2*n))[0]/sqrt(2*n)
            return (quad(mass,lo,hi)[0],
                    quad(lambda q:mass(q)*normal(q,sqrt(.5)),-10,10)[0])
        projected,husimi = measure(30)
        np.testing.assert_allclose(measure(22),(projected,husimi),atol=1.e-8,rtol=1.e-8)
        self.assertLess(quad(static,lo,hi)[0],husimi)
        # Brownian bridge average over the insertion time, not an operator
        # inequality for the exponential function.
        nodes,w = roots_legendre(36)
        sig = np.sqrt((1-nodes**2)/(4*t))
        def upper(q):
            return .5*static(q)*np.dot(w,normal(q,sig))
        bound = exp(.5/t)*quad(upper,-10.,10.,points=(lo,hi))[0]
        self.assertLess(projected,bound)


if __name__=="__main__":
    unittest.main()
