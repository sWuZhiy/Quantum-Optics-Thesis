"""Spin, oscillator, and detector checks independent of archived trajectories."""
import unittest
from pathlib import Path
import sys

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import ft_tc_crossing_fixed as fixed
import ft_tc_crossing_paths as paths
from ft_tc_crossing_spectrum import DELTA, blocks, matrices, readout, chi
from ft_tc_crossing_pilot import ratio_two, two_correction
from ft_tc_crossing_split import ambiguity
from ft_tc_crossing_estimator import robust_mean, run_sample


class Paths(unittest.TestCase):
    def test_oscillator_support_and_zero_mode(self):
        # The top state is occupied. Truncating x before taking x^4 fails here.
        for n in range(5):
            rho = np.diag([0]*n+[1])
            v = readout(rho)
            assert_allclose(v[[0,1,3]], [2*n+1, 6*n*n+6*n+3, 1])
        for m in (4, 16, 96):
            b, j = paths.basis(m)
            assert_allclose(b.sum(axis=1), 0, atol=3e-14)
            assert_allclose(b@b.T, np.eye(m-1), atol=3e-14)
            assert_allclose(b.T@b, np.eye(m)-1/m, atol=3e-14)
            self.assertEqual(sum(j == m//2), 1)

    def test_time_ordered_spin_trace_full_pauli_basis(self):
        n, T, h, m = 4, .214, .12, 8
        states = np.arange(1 << n)
        spins = 1 - 2*((states[:,None] >> np.arange(n)) & 1)
        bonds = (spins*np.roll(spins, 1, axis=1)).sum(axis=1)
        v = np.zeros((1 << n, 1 << n))
        for i in range(n):
            v[states, states ^ (1 << i)] = .5
        for module, d in ((paths, DELTA), (fixed, fixed.D)):
            z, kernel, packet = module.prepare(n, T, h, m)
            a = np.diag(-.2*bonds+d/2*spins.sum(axis=1))+h*v
            step = expm(-a/(m*T))
            expected = np.trace(expm(-a/T))
            self.assertAlmostEqual(np.exp(z)/expected, 1, places=12)
            shift = np.array([-.1, .4, -.5, -.05, .15, .05, -.12, .17])
            q = np.eye(len(v))
            for x in shift:
                q = q @ step @ expm(-x*v/(m*T))
            ratio = paths.trace_ratio(packet, T, np.array([shift, shift[::-1], np.zeros(m)]))
            assert_allclose(ratio, [q.trace()/expected]*2 + [1], atol=1.e-12, rtol=0.)
            # Check the nonzero-mode normalization directly by differentiation.
            vec = paths.basis(m)[0]
            eps = .0007
            amp = np.vstack([vec, -vec, np.zeros(m)])*eps
            l = np.log(paths.trace_ratio(packet, T, amp))
            obs = (l[:m-1]+l[m-1:-1]-2*l[-1])*m*T/(eps*eps*n)
            assert_allclose(obs, kernel, atol=1.e-7, rtol=1.e-6)

    def test_lehmann_limit(self):
        n, T, h = 4, .196, .4
        data = blocks(matrices(n), h)
        cont = chi(data, n, np.array([1/T]), modes=3)[0,:3]
        self.assertTrue(np.all(np.diff(cont) < 0))
        a, b = (paths.prepare(n, T, h, m)[1][:6:2] for m in (64, 128))
        self.assertLess(np.max(abs((4*b-a)/3-cont)), 1.e-6)
        self.assertLess(np.linalg.norm(b-cont), .26*np.linalg.norm(a-cont))

    def test_centroid_remainder_after_spatial_extrapolation(self):
        from ft_tc_crossing_extend import probability, expand
        # A short ring can prematurely drop the nodes needed for a fourth moment.
        n,T,L,k,m = 32000,.214,7,96,24
        h,p,w = probability(n,T,L,k)
        self.assertAlmostEqual(w.sum(), 1, places=12)
        self.assertGreater(w[23:].sum(), .002)
        # Exercise the patch on a tiny subset with a closed-form target.
        # Same action and same draws on both sides of the partition.
        n,T,L,k,m = 40,.16,4,5,4
        h,p,w = probability(n,T,L,k)
        indices = [0,1,3,4]
        j = 5
        _,reps,power,_ = fixed.config(j)
        pts = paths.paths(m,reps,power,fixed.KSEED+2000*j+m)
        vals = [fixed.corrected(n,x,T,m,L,pts) for x in h]
        data = dict(h=h[indices],weight=w[indices]/sum(w[indices]),flags=np.zeros(4))
        for i,key in enumerate(("base","full","half"),1):
            data[key] = np.tensordot(data["weight"], [vals[r][i] for r in indices], axes=1)
        got,diag = expand(data,h,p,w,100,(n,T,L,m,k),j)
        self.assertEqual(diag["added"], [2])
        for i,key in enumerate(("base","full","half"),1):
            assert_allclose(got[key],np.tensordot(w,[v[i] for v in vals],axes=1),
                            rtol=1.e-11,atol=1.e-14)

    def test_ratio_and_spin_weights(self):
        l, n = 6, 120
        rho = np.array([.13,.3,.43,.69,.91])
        def f(k):
            return np.log1p(rho**k)
        r = ratio_two(f(l-1)-(1-1/l)*f(l), l)
        assert_allclose(r, rho, rtol=1.e-12)
        assert_allclose(two_correction(r,n,l), f(n)/n-f(l)/l, atol=1.e-15)
        for t in fixed.TS:
            e = blocks(matrices(l,fixed.D), 0., True)
            z = np.log(sum(mult*np.exp(-level/t).sum() for mult, level,_ in e))
            self.assertAlmostEqual(z, fixed.origin(t,l), places=12)


class Detector(unittest.TestCase):
    def test_single_arm_ambiguity(self):
        d = ambiguity()
        self.assertGreater(float(d["B"][0]), 0)
        self.assertLess(float(d["A"][1]), 0)
        p = float(d["p"][0])
        for v, k in ((np.array([1.,1.]),"A"), (np.array([.9,1.1]),"B")):
            self.assertAlmostEqual(p*(v*v).mean()-3*(p*v.mean())**2, float(d[k][0]))

    def test_histogram_score_and_split_estimate(self):
        a = np.array([-4., 0., 3., 100.])
        reps = np.array([17,40,41,2])
        self.assertAlmostEqual(robust_mean(a,.1,reps), robust_mean(np.repeat(a,reps),.1))
        with self.assertRaises(ValueError):
            robust_mean([1, np.nan], .1)
        spec = dict(shots=2, pair_alpha=.1, mean_alpha=.1, score_alpha=.01)
        rec = dict(blind=spec, c=1., gap=.5, step=.5, bias_up=.02, bias_down=.02, radius=.1)
        x = np.array([[1,1,1,1],[-1,-1,-1,-1]])
        self.assertEqual(run_sample(x,rec,True)["binder_sign"], "positive")
        self.assertEqual(run_sample(np.array([2,2]),rec,False)["binder_sign"], "positive")
        self.assertEqual(run_sample(np.zeros_like(x),rec,True)["binder_sign"], "unresolved")
        for bad in (x, [0,65536], [1.5,2.5], [1]):
            with self.assertRaises(ValueError):
                run_sample(bad,rec,False)
