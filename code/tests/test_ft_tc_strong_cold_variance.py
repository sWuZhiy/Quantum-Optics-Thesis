"""Independent checks for the all-size joint thermal-mean obstruction."""
from fractions import Fraction as F
from math import exp, sqrt
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from ft_tc_strong_cold_variance import (margin, box, point, lo, fmt, verified)
from test_ft_tc_strong_cold import dense_ring


class SourceMoments(unittest.TestCase):
    def test_real_source_and_conditioned_q(self):
        # Opposite forces yield u<0. The individual path is non-Hermitian.
        beta = 7.
        for levels in (18, 28):
            a = np.diag(np.sqrt(np.arange(1,levels)), 1)
            n = a.T@a
            q = (a+a.T)/sqrt(2)
            p = (a-a.T)/(1j*sqrt(2))
            U = np.eye(levels)
            left = right = 0.
            for beg,end,f in ((0., 3., .47), (3., beta, -.31)):
                U = expm(-(end-beg)*(n+f*(a+a.T)))@U
                left -= f*(exp(-beg)-exp(-end))/(1-exp(-beta))
                right -= f*(exp(end-beta)-exp(beg-beta))/(1-exp(-beta))
            U /= np.trace(U)
            B = 1/(exp(beta)-1)
            u = left*right
            self.assertLess(u,0)
            self.assertAlmostEqual(np.trace(U@n),B+u,places=11)
            self.assertAlmostEqual(np.trace(U@(n@n-n)),2*B**2+4*B*u+u*u,places=11)
            self.assertAlmostEqual(np.trace(U@p@p),.5+B-(left-right)**2/2,places=11)
            for k in (.1, 1.4):
                char = np.trace(U@expm(1j*k*q))
                target = np.exp(1j*k*(left+right)/sqrt(2)-(.5+B)*k*k/2)
                self.assertLess(abs(char-target),1.e-11)


class VarianceCertificate(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = ROOT / "results/runs/2027-01-01-ft-tc-strong"
        cls.rec = verified(folder/"cold_variance.json")
        cls.peaks = verified(folder/"peaks9.json")
        cls.old = verified(folder/"discrimination.json")

    def test_every_size_and_pressure_step(self):
        self.assertTrue(self.rec["passed"])
        self.assertEqual(len(self.rec["cases"]),2)
        for row,peak,old in zip(self.rec["cases"],self.peaks["cases"],self.old["cases"],strict=True):
            self.assertEqual(row["delta"],peak["delta"])
            self.assertEqual(set(row["stations"]),{"P","joint","Q"})
            for tag,v in row["stations"].items():
                g = box(peak["stations"][tag]["g"])
                M = lo(1/(16*g*g))
                beta = 1/box(v["T"])
                coeff = [point(c) for c in v["coefficients"]]
                self.assertEqual(len(coeff),45)
                n = old["stations"][tag]["necessary_means"]["min_N"]
                self.assertEqual(n,v["original"])
                target, rate = map(F,(v["target"],v["J_per_site_max"]))
                for panel in v["panels"]:
                    k, cut = map(point,(panel["kappa"],panel["x"]))
                    y, dy = margin(coeff,M-k,cut,beta)
                    self.assertEqual((fmt(y.lo),fmt(dy.lo)),(panel["margin"],panel["derivative"]))
                    self.assertGreater(min(y.lo,dy.lo),0)
                    for step in panel["exclusions"]:
                        self.assertEqual(step["first"],n)
                        self.assertGreaterEqual(step["last"],n)
                        a,b,c = map(F,step["variance"])
                        self.assertLessEqual(rate*(a*step["last"]+b+c/n),F(step["check"]))
                        self.assertLess(F(step["check"]),target)
                        n = step["last"]+1
                self.assertEqual(n,v["min_N"])
                self.assertTrue(10000*v["original"] < n < v["mean_N"])

    def test_six_spin_bound_against_tensor_hamiltonian(self):
        # Diagnostic at selected fields and both ends of each temperature strip.
        for row in self.rec["cases"]:
            delta = F(row["delta"])
            for v in row["stations"].values():
                coeff = [float(z) for z in v["coefficients"]]
                cut = float(v["panels"][-1]["x"])
                for x in (cut,.19,1.6):
                    e = dense_ring(6,delta,x)
                    for t in map(float,v["T"]):
                        a, b = exp(-float(delta)/t), exp(-(.8+float(delta))/t)
                        gap = sqrt((1-a)**2+4*b)
                        lam = (1+a+gap)/2
                        rho = (1+a-gap)/(2*lam)
                        val = np.exp(-e/t).sum()/lam**6-rho**6
                        upper = 1+sum(c*(x/t)**j for j,c in enumerate(coeff,1))
                        self.assertLess(val,upper*(1+2.e-12))


if __name__ == "__main__":
    unittest.main()
