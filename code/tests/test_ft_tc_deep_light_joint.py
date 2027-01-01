"""Safe worker reduction and physical checks of the contrast design."""
import itertools
from contextlib import redirect_stdout
from io import StringIO
import json
import math
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"code/src"))
import ft_tc_deep_light as light
import ft_tc_deep_light12_safe as worker
import ft_tc_deep_light12_plain as plain
import ft_tc_deep_light_joint as joint

RUN = ROOT/"results/runs/2027-01-01-ft-tc-deep"


class JointTests(unittest.TestCase):
    def test_direct_contractions(self):
        g, t, p, q = light.CASES["0.40005"]["P"]
        for n in (4, 6):
            s = worker.safe_spectrum(n, .40005, g, 24, verbose=False)
            with redirect_stdout(StringIO()):
                r, rho = plain.analyze(s, t, p, q)
            ref, rho0 = light.analyze(s, t, p, q)
            np.testing.assert_allclose(rho, rho0, rtol=0, atol=1e-13)
            for key in ("slopes", "center_peaks", "shot_std", "orders_1_3_5", "false_match_h"):
                np.testing.assert_allclose(r[key], ref[key], rtol=1e-10, atol=3e-13)
        strong = worker.safe_spectrum(4, .4, .85, 18, verbose=False)
        state = strong.trace(strong.probabilities(.125))
        peaks = plain.peak_positions(state, 4)
        self.assertGreater(peaks[0], .4)
        np.testing.assert_allclose(peaks, light.stats(state, 4)["peak_locations_nonnegative"],
                                   rtol=0, atol=1e-11)

    def test_safe_reduction(self):
        for n, driver in ((3, "evr"), (5, "ev"), (6, "evr")):
            s = worker.safe_spectrum(n, .40005, .54771, 12, driver, chunk=17, verbose=False)
            ref = light.spectrum(n, .40005, .54771, 12)
            for raw in (s, ref):
                self.assertLess(raw.virial_error, 1e-11)
            def outputs(spec):
                return light.thermal(spec, np.array([.1255, .128, .71]))
            one, two = outputs(s), outputs(ref)
            for k in ("rho", "slope", "force", "edge", "data", "var"):
                np.testing.assert_allclose(one[k], two[k], atol=2e-12, rtol=1e-11)

    def test_gaussian_transfer(self):
        for k in range(4):
            v = light.weights(k)
            self.assertEqual(joint.transfer(v, 0.), 1.)
            self.assertEqual(joint.transfer(v, 0., .8), 1.)
            for sigma in (.2, 1., 1.5, 2.):
                from scipy.integrate import quad
                odd = [quad(lambda t:math.exp(-t*t/(2*sigma*sigma))/
                            (math.sqrt(2*math.pi)*sigma), -j, j)[0]
                       for j in range(1, len(v)+1)]
                self.assertAlmostEqual(joint.transfer(v, sigma), np.dot(v, odd), places=12)
        self.assertLess(joint.transfer(light.weights(3), 1.), 0)
        self.assertLess(joint.transfer(light.weights(2), 1.5), 0)
        self.assertGreater(joint.transfer(light.weights(1), 1.5), 0)

    def test_optimal_pair(self):
        for sigma in (.01, .11, .6, 1., 3.):
            best = joint.continuous(sigma)
            minimum = minimize_scalar(lambda x:-joint.efficiency(x, 1., sigma),
                                      method="bounded", bounds=(0., 1.))
            self.assertAlmostEqual(-minimum.fun, best["efficiency"], places=8)
            # Independent constrained linear program on all four pairs
            # of points with an L1 budget represented by signed parts.
            from scipy.optimize import linprog
            r = 4*sigma
            kernel = np.array([joint.response(j, r) for j in range(1, 5)])
            nodes = np.arange(1, 5)
            lp = linprog(np.r_[-kernel, kernel], A_ub=[np.ones(8)], b_ub=[1],
                         A_eq=[np.r_[nodes, -nodes]], b_eq=[0], method="highs")
            grid = max(joint.efficiency(i, j, r) for i, j in itertools.combinations(nodes, 2))
            self.assertTrue(lp.success)
            self.assertAlmostEqual(-lp.fun, grid, places=8)
            self.assertLessEqual(grid, best["efficiency"]+1e-11)

    def test_joint_sweeps(self):
        raw = json.loads((RUN/"light.json").read_bytes())
        saved = json.loads((RUN/"light_joint.json").read_bytes())
        self.assertEqual(len(saved["rows"]), len(raw["rows"]))
        for r, s in zip(raw["rows"], saved["rows"]):
            self.assertEqual(r["N"], s["N"])
            self.assertEqual(r["delta"], s["delta"])
            self.assertEqual(r["station"], s["station"])
            self.assertGreater(s["fine"]["min_scaled_ratios"]["U_Z"], 18)
            self.assertGreater(s["observed_scaled_ratios"]["U_Z"][0], 200)
            # Independent off-center temperature pairs in the stored data.
            ii = np.abs(r["fine"]["offsets"]) <= joint.HALF_SPAN
            a = np.array(r["fine"]["readouts"])[ii]
            for i, j in itertools.combinations(a, 2):
                y, z, u, y_free, u_free = j-i
                b = s["fine"]["min_scaled_ratios"]
                for v, key in ((u/abs(z), "U_Z"), (u/abs(y), "U_Y"),
                               (u_free/abs(y_free), "U_free_Y_free")):
                    self.assertGreater(v*r["P"]/r["Q"], b[key])


if __name__ == "__main__":
    unittest.main()
