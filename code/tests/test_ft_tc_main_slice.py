"""Search checks against known wells and the noninteracting spin limit."""
import math
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_main_slice import sampled_minima
from ft_tc_translation_ed import free_energy


class LandscapeTests(unittest.TestCase):
    def test_keeps_normal_and_nonzero_coexisting_minima(self):
        # Exact sixth-order Landau coexistence: D=x^2(x^2-a^2)^2.
        a = 0.37
        result = sampled_minima(lambda x: x*x*(x*x-a*a)**2,
                                np.linspace(0, 1, 101).tolist(), 1e-8)
        self.assertEqual(result["best"]["h"], 0)
        interior = [p for p in result["candidates"] if p["kind"] == "interior"]
        self.assertEqual(len(interior), 1)
        self.assertAlmostEqual(interior[0]["h"], a, places=7)

    def test_search_does_not_discard_second_well(self):
        result = sampled_minima(lambda x: (x-.2)**2*(x-.7)**2,
                                np.linspace(0, 1, 81).tolist(), 1e-8)
        points = sorted(p["h"] for p in result["candidates"] if p["kind"] == "interior")
        np.testing.assert_allclose(points, [.2, .7], atol=1e-7)

    def test_noninteracting_spin_free_energy_and_equilibrium(self):
        T, Delta, omega, g = .25, .2, 1., .8
        def exact(h):
            radius = math.hypot(Delta, h)
            return -T * float(np.logaddexp(radius/(2*T), -radius/(2*T)))
        f0 = free_energy(T, 0, Delta, 0, 5)
        for h in [0, .02, .3, 1.5]:
            self.assertAlmostEqual(free_energy(T, 0, Delta, h, 5), exact(h), places=13)
        # Solve the exact single-spin stationarity equation independently.
        lo, hi = 1e-8, 4*g*g/omega
        for _ in range(100):
            mid = (lo + hi)/2
            radius = math.hypot(Delta, mid)
            residual = omega/(8*g*g) - math.tanh(radius/(2*T))/(2*radius)
            if residual < 0:
                lo = mid
            else:
                hi = mid
        expected = (lo + hi)/2
        result = sampled_minima(
            lambda h: omega*h*h/(16*g*g) + free_energy(T, 0, Delta, h, 5)-f0,
            np.linspace(0, 4*g*g/omega, 61).tolist(), 1e-7)
        self.assertAlmostEqual(result["best"]["h"], expected, places=6)

    def test_normal_minimum_at_endpoint(self):
        result = sampled_minima(lambda x: x*x+x**4, [0., .1, .3, 1.], 1e-6)
        self.assertEqual(result["best"]["h"], 0.)
        self.assertFalse(any(p["kind"] == "interior" for p in result["candidates"]))


if __name__ == "__main__":
    unittest.main()
