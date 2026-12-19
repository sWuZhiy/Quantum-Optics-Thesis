"""Tests for the cluster QMC implementations (numpy reference and C library)."""

import math
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import ft_tc_qmc_cluster as q  # noqa: E402
import ft_tc_qmc_cluster_c as qc  # noqa: E402


def exact_2x2(T=1.0, h=2.0, J=-0.2, Delta=0.2, M=2, L=2):
    """Exact Trotter 2D-classical moments on a 2x2 torus by enumeration."""
    p = q.model_params(T, h, J=J, Delta=Delta, M=M, L=L)
    n = 1 << (M * L)
    w = np.empty(n)
    Ns = np.empty(n)
    for st in range(n):
        s = np.array([1 - 2 * ((st >> b) & 1) for b in range(M * L)]).reshape(M, L)
        e = (p["Ks"] * np.sum(s * np.roll(s, -1, axis=1))
             + p["Kt"] * np.sum(s * np.roll(s, -1, axis=0))
             + p["Hf"] * np.sum(s))
        w[st] = math.exp(e)
        Ns[st] = np.sum(s != np.roll(s, -1, axis=0))
    w /= w.sum()
    return float(np.dot(w, Ns))


def exact_2d_general(L, M, T=0.2570, h=0.036075769009898784, J=-0.2, Delta=0.2):
    """Exact Trotter-2D moments on an M x L torus by enumeration (M*L <= 16)."""
    p = q.model_params(T, h, J=J, Delta=Delta, M=M, L=L)
    n = 1 << (M * L)
    st = np.arange(n)
    bits = ((st[:, None] >> np.arange(M * L)[None, :]) & 1).astype(np.int8)
    s = 1 - 2 * bits.reshape(n, M, L)
    e = (p["Ks"] * np.sum(s * np.roll(s, -1, axis=2), axis=(1, 2))
         + p["Kt"] * np.sum(s * np.roll(s, -1, axis=1), axis=(1, 2))
         + p["Hf"] * np.sum(s, axis=(1, 2)))
    e = e - np.max(e)
    w = np.exp(e)
    w /= w.sum()
    N = np.sum(s != np.roll(s, -1, axis=1), axis=(1, 2)).astype(float)
    est = L * p["tanh_u"] + N * (p["coth_u"] - p["tanh_u"]) / M
    return float(np.dot(w, N)), float(np.dot(w, est))


class ParamsTests(unittest.TestCase):
    def test_trotter_relations(self):
        p = q.model_params(0.257, 0.036075769, M=16, L=8)
        self.assertAlmostEqual(p["u"], (1.0 / 0.257 / 16) * 0.036075769 / 2, places=15)
        self.assertAlmostEqual(p["Ks"], abs(-0.2) / 0.257 / 16, places=15)
        self.assertAlmostEqual(math.exp(-2.0 * p["Kt"]), math.tanh(p["u"]), places=14)
        self.assertAlmostEqual(p["pt_break"], math.tanh(p["u"]), places=15)
        self.assertAlmostEqual(p["ps_break"], math.exp(-2.0 * p["Ks"]), places=15)
        self.assertEqual(p["ghost_spin"], -1)
        self.assertAlmostEqual(p["coth_u"] * p["tanh_u"], 1.0, places=14)

    def test_estimator_weights(self):
        # est_N = L tanh u + N (coth u - tanh u)/M  <=>  T/M (time-bond sum)
        p = q.model_params(0.257, 0.036075769, M=16, L=8)
        N = 2.0
        est = 8 * p["tanh_u"] + N * (p["coth_u"] - p["tanh_u"]) / 16
        T = (16 * 8 - N) * p["tanh_u"] + N * p["coth_u"]
        self.assertAlmostEqual(est, T / 16, places=13)


class StationaryTests(unittest.TestCase):
    def test_numpy_sweep_matches_exact_2x2(self):
        exact = exact_2x2()
        r = q.run_chain(L=2, M=2, beta=1.0, h=2.0, samples=3000, thermal=40,
                        seed=0, want_rb=False)
        self.assertLess(abs(r["N_mean"] - exact), 0.08)

    def test_c_chain_matches_exact_2x2(self):
        exact = exact_2x2()
        r = qc.run_chain_c(L=2, M=2, beta=1.0, h=2.0, samples=400000,
                           thermal=40, seed=1, nblocks=50)
        self.assertLess(abs(r["N_mean"] - exact), 0.02)
        self.assertLess(abs(r["rb_mean"] - exact), 0.02)
        self.assertLess(abs(r["est_mean"] - r["est_rb_mean"]), 0.03)

    def test_c_chain_matches_ed_small(self):
        # L=4, M=16, T=1, h=0.5: ED (exact quantum) <sum sx>_rot = 0.948333578
        r = qc.run_chain_c(L=4, M=16, beta=1.0, h=0.5, samples=400000,
                           thermal=40, seed=2, nblocks=50)
        self.assertLess(abs(r["est_rb_mean"] - 0.948333578), 0.05)

    def test_c_chain_matches_exact_2d_L8_M2(self):
        # L=8, M=2, T=.257, h*: exact enumeration of the 2D Trotter weight
        exN, ex_est = exact_2d_general(8, 2)
        self.assertAlmostEqual(ex_est, 0.376741, places=4)
        r = qc.run_chain_c(L=8, M=2, beta=1.0 / 0.2570, h=0.036075769009898784,
                           samples=2000000, thermal=40, seed=3, nblocks=50)
        self.assertLess(abs(r["est_rb_mean"] - ex_est), 0.006)
        self.assertLess(abs(r["N_mean"] - exN), 0.002)


if __name__ == "__main__":
    unittest.main()
