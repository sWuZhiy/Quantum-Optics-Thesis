"""Controls for the low-temperature ring inequalities and determinant tests."""
from fractions import Fraction as F
from math import exp, lcm, log1p, sqrt
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/src"))
from ft_tc_strong_cold import (bareiss, entropy, exclude_zero, graph, ground, inertia,
                               matrix, polynomial, settings, small, transformed)
from ft_tc_upper_join import verified


def dense_ring(n, delta, x):
    """Construct the unrotated Pauli model directly from tensor products."""
    z = np.diag([1., -1.])
    flip = np.array([[0., 1.], [1., 0.]])
    eye = np.eye(2)
    shift = n*(.2+float(delta)/2)*np.eye(1 << n)
    for j in range(n):
        terms = [np.ones((1, 1)) for _ in range(3)]
        for k in range(n):
            terms[0] = np.kron(terms[0], z if k in (j, (j+1) % n) else eye)
            terms[1] = np.kron(terms[1], z if k == j else eye)
            terms[2] = np.kron(terms[2], flip if k == j else eye)
        shift += -.2*terms[0]+float(delta)/2*terms[1]+np.sqrt(float(x))/2*terms[2]
    return np.linalg.eigvalsh(shift)


class ColdBounds(unittest.TestCase):
    def test_independent_ring_spectrum(self):
        for delta in (F(".3985"), F(".3995")):
            x = settings(delta)[0]
            for n in (4, 5, 6):
                values = dense_ring(n, delta, x)
                lower, upper = ground(n, x, 14, delta=delta)
                self.assertLessEqual(upper-lower, F("1e-14"))
                self.assertAlmostEqual(float(lower), values[0], places=12)
                if n == 4:
                    for line in map(F, ("-.004", ".18", "1.195", "1.591", "2.4")):
                        self.assertEqual(inertia(n, x, line, delta=delta), sum(values < float(line)))
            # Resolving the 5/6 difference needs more than double precision.
            e4, e5, e6 = (ground(n, x, 23, delta=delta) for n in (4, 5, 6))
            self.assertLess(e4[1]/4, e6[0]/6)
            self.assertLess(e6[1]/6, e6[0]-e5[1])

    def test_independent_thermal_trace(self):
        # A floating-point diagnostic only. The proof below the temperature
        # ceiling is provided by the interval and rational calculations.
        for delta in (F(".3985"), F(".3995")):
            x, m, left, right, cap = settings(delta)
            for t in (.05, .06):
                q = exp(-float(delta)/t)
                z = exp(-(float(delta)+.8)/t)
                f0 = -t*log1p(2*z/(1-q+sqrt((1-q)**2+4*z)))

                def total(n, u):
                    v = dense_ring(n, delta, u)
                    return v[0]-t*log1p(np.exp((v[0]-v[1:])/t).sum())

                self.assertGreater((f0+total(5, x)-total(6, x))/float(x), float(m))
                self.assertLess((f0-total(4, x)/4)/float(x), float(cap))
                for edge in (left, right):
                    self.assertLess((f0-total(4, edge)/4)/float(edge), float(m))

    def test_manifest_and_coverage(self):
        data = verified(ROOT / "results/runs/2027-01-01-ft-tc-strong/cold.json")
        self.assertTrue(data["passed"])
        self.assertEqual(data["T"], ["0", "0.06"])
        self.assertEqual([r["delta"] for r in data["cases"]], ["0.3985", "0.3995"])
        for row in data["cases"]:
            values = row["values"]
            self.assertGreater(F(values["M"][0]), F(values["alpha"][1]))
            self.assertEqual(F(row["large"][0]["x"][0]), F(values["x"][1]))
            self.assertEqual(F(row["large"][-1]["x"][1]), F("1.5"))
            for name in ("x", "P", "M", "g"):
                a, b = map(F, values[name])
                l, r = map(F, row["zero"][name])
                self.assertTrue(a < l < r < b)

    def test_determinant_reconstruction(self):
        delta = F(".3985")
        for invariant in (True, False):
            graph4 = graph(4, invariant, delta)
            c, b = F("1.1985"), F("-2.1100001")
            coeff = polynomial(4, c, b, invariant, delta=delta)
            for x in (F(1, 251), F(2, 11), F(5, 4)):
                e = c+b*x
                det = bareiss(matrix(graph4, x, e))
                scale = F(lcm(2000, c.denominator, b.denominator),
                          lcm(2000, 2*x.denominator, e.denominator))
                direct = det*scale**len(graph4)
                self.assertEqual(direct, sum(v*x**j for j, v in enumerate(coeff)))

    def test_interval_crossing_is_rejected(self):
        # p(x)=(2x-1)^2+1 is positive but has a zero middle Bernstein coefficient.
        self.assertEqual(transformed([2, -4, 4], F(0), F(1)), [2, 0, 2])
        self.assertEqual(exclude_zero([2, -4, 4], F(0), F(1)), (2, 1))
        with self.assertRaises(ArithmeticError):
            exclude_zero([1, -4, 4], F(0), F(1))
        with self.assertRaises(ArithmeticError):
            graph(4, True, F(1, 7))

    def test_uniform_small_field_and_entropy(self):
        for delta in (F(".3985"), F(".3995")):
            _, m, left, edge, cap = settings(delta)
            for limit, slope in ((left, m), (edge, cap)):
                info = small(delta, limit, slope)
                self.assertGreater(F(info["margin"][0]), 0)
                self.assertLess(F(info["alpha_max"]), m)
                self.assertEqual([z["origin_order"] for z in info["certificates"]], [1, 4, 4, 4])
            data = entropy(delta, edge, m)
            self.assertLess(F(data["abs_Q_max"]), F("1.2e-9"))
            self.assertGreater(F(data["normal_heat_max"]), 0)


if __name__ == "__main__":
    unittest.main()
