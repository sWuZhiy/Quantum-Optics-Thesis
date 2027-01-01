"""Small, independent numerical and algebraic checks for the crossing."""
from decimal import Decimal, localcontext
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import ft_tc_crossing_binder as binder
import ft_tc_crossing_family_integer as proof
from ft_tc_crossing_fredholm import pt, S, ONE, ZERO, elementary
from ft_tc_crossing_moments import coefficients


class Mixed(unittest.TestCase):
    def test_full_powers_including_short_periodic_bonds(self):
        for n in range(1, 5):
            states = np.arange(1 << n)
            sigma = 1 - 2 * ((states[:, None] >> np.arange(n)) & 1)
            bonds = np.sum(np.roll(sigma, 1, axis=1)*sigma, axis=1)
            flip = np.zeros((len(states), len(states)), dtype=np.int64)
            for j in range(n):
                flip[states, states ^ (1 << j)] = 1
            for d0 in (0, 1):
                terms = coefficients(n, (d0, 6, 6, 3))
                # Seven v values and four distinct u^2 values determine
                # every coefficient of this bivariate polynomial.
                for v in range(-3, 4):
                    for u in range(4):
                        matrix = u*flip + np.diag(bonds+(d0+v)*sigma.sum(axis=1))
                        power = np.eye(len(matrix), dtype=np.int64)
                        for row in terms:
                            expected = sum(c*v**j*u**(2*k) for k,col in enumerate(row)
                                           for j,c in enumerate(col))
                            self.assertEqual(expected, int(power.trace()))
                            power = power @ matrix

    def test_newton_and_rank(self):
        # Toy transfer spectrum (1, .25, 2x, 3x), exact at all orders.
        rho = pt(".25")
        traces = []
        for n in range(1, 6):
            traces.append([[ONE+pt(str(.25**n)), *([ZERO]*(n-1)),
                            (2**n+3**n)*ONE, *([ZERO]*(5-n))]])
        e = elementary(traces, rho, 0, 5)
        expected = [[1], [1.25, 5], [.25, 6.25, 6], [0, 1.25, 7.5], [0, 0, 1.5], []]
        for term, ref in zip(e, expected, strict=True):
            for interval, value in zip(term[0], ref+[0]*(6-len(ref)), strict=True):
                self.assertEqual((interval-pt(str(value))).sign(), 0)
                self.assertLess(interval.hi-interval.lo, 10)


class Scaling(unittest.TestCase):
    def test_cold_continuation_by_quadrature(self):
        q = pt(".873")
        table = binder.generate(q.lo)
        for u in (0, 1.2, 2.06, 3, 6):
            for k, line in enumerate(table):
                def density(y):
                    return y**(2*k)*np.exp(-y*y*((y*y-.873*u)**2+(1-.873**2)*u*u))

                direct = quad(density, 0, 6, epsabs=1.e-14, epsrel=1.e-12)[0]
                v = binder.at(line, pt(str(u)))
                self.assertAlmostEqual(v.lo/S, direct, delta=1.e-12)
                self.assertLess((v.hi-v.lo)/S, 1.e-38)

    def test_integer_quadrature_moments_and_exponential(self):
        p = proof.P
        for k in (0, 1, 7, 42, 43):
            low = sum(w*x**k for x, _, w, _ in proof.nodes())
            high = sum(w*x**k for _, x, _, w in proof.nodes())
            self.assertLessEqual((k+1)*low, p**(k+1))
            self.assertGreaterEqual((k+1)*high, p**(k+1))
        with localcontext() as ctx:
            ctx.prec = 72
            for z in (0, 1, p//10, p, 96*p-1, 96*p, 200*p):
                a, b = proof.expneg(z)
                value = (-Decimal(z)/p).exp()*p
                self.assertLessEqual(a, value)
                self.assertGreaterEqual(b, value)

    def test_low_and_high_curvatures(self):
        # At xi=0, the two endpoint roots and the interior root separate
        # into Gaussian peaks. The Binder crossing has p=log(2).
        p = proof.P
        a = proof.get("0.68")
        b = proof.get("0.71")
        lo, left, right, hi = proof.integral(0, 0, a, b)
        self.assertGreater(3*lo[1]**2, left[0]*left[2])
        self.assertLess(3*hi[1]**2, right[0]*right[2])
        self.assertGreater(proof.mul(p, lo[1]), 0)
