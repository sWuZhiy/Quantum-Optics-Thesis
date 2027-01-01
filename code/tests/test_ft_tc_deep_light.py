"""Independent Gibbs matrices, extrapolation controls and thermal sweep tests."""
import json
from math import comb
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"code/src"))
import ft_tc_deep_light as light

FOLDER = ROOT/"results/runs/2027-01-01-ft-tc-deep"


def dense(n, delta, g, levels, t):
    """No symmetry reduction. Use the canonical spin and photon product basis."""
    z = np.diag([1., -1.])
    x = np.array([[0., 1.], [1., 0.]])
    def at(p, i):
        return np.kron(np.kron(np.eye(1 << i), p), np.eye(1 << (n-i-1)))
    ising = sum(-.2*at(z, i)@at(z, (i+1)%n)+delta*at(z, i)/2 for i in range(n))
    a = np.diag(np.sqrt(np.arange(1, levels)), 1)
    coupling = g/np.sqrt(n)*np.kron(a+a.T, sum(at(x, i) for i in range(n)))
    h = np.kron(a.T@a, np.eye(1 << n))+np.kron(np.eye(levels), ising)+coupling
    rho = expm(-h/t)
    rho /= rho.trace()
    u = np.trace(rho@h)
    slope = (rho@h-u*rho)/t**2
    def spintrace(r):
        return np.trace(r.reshape(levels, 1 << n, levels, 1 << n), axis1=1, axis2=3)
    edge = np.zeros_like(coupling)
    length = 1 << n
    edge[-length:, :-length] = coupling[-length:, :-length]
    edge[:-length, -length:] = coupling[:-length, -length:]
    return (np.linalg.eigvalsh(h), spintrace(rho), spintrace(slope), u/n,
            -np.trace(coupling@rho)/(2*n), levels*np.trace(edge@rho)/(4*n))


class LightTests(unittest.TestCase):
    def test_independent_dense_thermal_trace(self):
        for n, levels, t in ((3, 4, .78), (4, 6, .146)):
            delta, g = .40005, .751
            values, state, df, u, force, edge = dense(n, delta, g, levels, t)
            s = light.spectrum(n, delta, g, levels)
            vals = np.sort(np.repeat(s.e, s.multiplicity))
            np.testing.assert_allclose(vals, values, rtol=0, atol=4e-13)
            raw = light.thermal(s, np.array([t, t+.021]))
            np.testing.assert_allclose(state, raw["rho"][0], atol=2e-13, rtol=0)
            np.testing.assert_allclose(raw["data"][0, 1:3], [force+edge, u], atol=2e-13, rtol=0)
            self.assertAlmostEqual(raw["force"][0], force, places=12)
            self.assertAlmostEqual(raw["edge"][0], edge, places=12)
            self.assertGreater(abs(edge), 1e-5)
            slope = light.taylor(s, t)[1]/t
            self.assertAlmostEqual(slope[0], np.arange(levels)@df.diagonal()/n, places=11)
            a = np.diag(np.sqrt(np.arange(1, levels)), 1)
            self.assertAlmostEqual(slope[1], np.trace(df@a@a)/n, places=11)
            w = s.probabilities(t)
            np.testing.assert_allclose(df, s.trace(w*(s.e-w@s.e)/t**2), rtol=0, atol=3e-12)

    def test_free_oscillator_and_reweighting(self):
        s = light.spectrum(3, .41, 0., 12)
        for t in (.115, .151, .23):
            thermal = light.thermal(s, np.array([t]))
            r = np.exp(-np.arange(s.L)/t)
            np.testing.assert_allclose(thermal["rho"][0], np.diag(r/r.sum()), rtol=0, atol=1e-13)
            self.assertAlmostEqual(thermal["data"][0, 3], 0., places=13)
            self.assertAlmostEqual(thermal["slope"][0, 3], 0., places=12)
            self.assertAlmostEqual(thermal["data"][0, 1], 0., places=13)

    def test_jump_and_smooth_controls(self):
        # Two independent polynomials with different slopes and a genuine
        # unit step. Intercept subtraction should recover that step exactly.
        for degree in range(4):
            w = light.weights(degree)
            j = np.arange(1, degree+2)
            high = sum(2*j**r for r in range(degree+1))
            low = sum((-j)**r for r in range(degree+1))
            self.assertEqual(w@(high-low), 1)
            self.assertEqual(2*sum(np.square(w)), 2*(comb(2*degree+2, degree+1)-1))
        series = np.eye(6)
        for degree, power, value in ((0, 1, 2), (1, 3, -12), (2, 3, 12), (3, 5, -480)):
            y = light.contrast(series, .5, degree)
            self.assertEqual(y[power], value*(.5**power))
            self.assertTrue(np.all(y[:power] == 0))

    def test_decimal_endpoints(self):
        s = light.spectrum(3, .40005, .547, 6)
        t = .1255
        a = light.taylor(s, t)
        for h in (light.WINDOWS[-1], light.WINDOWS[0]):
            direct = light.decimal_contrast(s, t, h)
            predicted = [light.contrast(a, h/t, r) for r in range(4)]
            np.testing.assert_allclose(direct, predicted, rtol=1e-9, atol=0)

    def test_saved_sweeps(self):
        data = json.loads((FOLDER/"light.json").read_bytes())
        self.assertEqual(len(data["rows"]), 16)
        for row in data["rows"]:
            f = row["fine"]
            self.assertEqual(f["eigenstates"], (1 << row["N"])*f["levels"])
            self.assertLess(row["compare"]["max_trace_distance"], 1e-7)
            self.assertEqual(f["center_peaks"], [0.])
            self.assertEqual(len(f["windows"]), 13)
            for w in (f["windows"][0], f["windows"][-1]):
                np.testing.assert_allclose(w["decimal48"], w["delta"], rtol=2e-8, atol=0)
            self.assertLess(f["false_match_h"][2], f["false_match_h"][0])
            self.assertLess(f["false_match_h"][0], f["false_match_h"][1])
            for j, target in enumerate((1, 3, 3, 5)):
                np.testing.assert_allclose(f["fitted_powers"][j], target, atol=.001, rtol=0)


if __name__ == "__main__":
    unittest.main()
