"""Small checks independent of the saved runs, including the shared-site r=2 case."""
import math
from itertools import product
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_d039_flank import assess
from ft_tc_quartic import infinite_chain
from ft_tc_quartic_mechanism import cut, decompose, quartic, root, slope
from ft_tc_sextic_infinite import infinite_coefficients


class QuarticTests(unittest.TestCase):
    def test_limits_and_reflection(self):
        T = .255
        f = decompose(T, 0., 0.)
        self.assertAlmostEqual(f["a4"], 1/(192*T**3), places=12)
        self.assertAlmostEqual(f["bond"], 0., places=12)
        for J, d in [(-.2, 0.), (0., .2)]:
            self.assertAlmostEqual(decompose(T, J, d)["tail"], 0., places=13)
        for J in [-.2, .1]:
            a, b = decompose(T, J, .25), decompose(T, J, -.25)
            for term in ("site", "bond", "tail", "a4"):
                self.assertAlmostEqual(a[term], b[term], places=12)
            self.assertLess(a["tail"], 0.)
        with self.assertRaises(ValueError):
            decompose(0., -.2, .1)

    def test_covariance_from_full_segment_weights(self):
        T, d = .255, .2
        for J in (-.2, .1):
            spin = [-1, 1]
            k = np.array([[math.exp(-(J*s*t+d*(s+t)/4)/T) for t in spin] for s in spin])
            lam, eig = np.linalg.eigh(k)
            v = eig[:, -1]
            z = decompose(T, J, d)

            def b(l, s, t):
                x = -s*(d+2*J*(l+t))
                return (x/T+math.expm1(-x/T))/x**2

            for r in (2, 3, 4):
                gram, mass = 0., 0.
                for ids in product(range(2), repeat=r+3):
                    p = v[ids[0]]*v[ids[-1]]*math.prod(
                        k[i,j]/lam[-1] for i,j in zip(ids, ids[1:]))
                    row = [spin[i] for i in ids]
                    gram += p*b(*row[:3])*b(*row[-3:])
                    mass += p
                self.assertAlmostEqual(mass, 1., places=12)
                cov = gram - z["mu"]**2
                predicted = -16/T*z["tail"]*(1-z["rho"])*z["rho"]**(r-2)
                self.assertAlmostEqual(cov, predicted, places=10)

    def test_two_representations_and_cut(self):
        for d, sign in [(0.15, 1), (.20, -1), (.25, -1), (.30, 1)]:
            v = quartic(.255, d)
            self.assertGreater(sign*v, 0.)
            self.assertGreater(cut(.255, d, 4), 0.)
            self.assertGreater(sign*cut(.255, d, 5), 0.)
            for ref in [infinite_chain, infinite_coefficients]:
                self.assertAlmostEqual(v, ref(.255, -.2, d)["a4"], places=11)

    def test_implicit_slopes(self):
        def upper(d):
            return root(lambda t: quartic(t, d), .245, .265)
        h = 1e-4
        for d, sign in [(.2, 1.), (.25, -1.)]:
            v = slope(upper(d), d, 1e-5)
            direct = (upper(d+h)-upper(d-h))/(2*h)
            self.assertGreater(sign*direct, 0.)
            self.assertAlmostEqual(direct, v["slope_core"]+v["slope_tail"], places=6)


class ProbeTests(unittest.TestCase):
    def test_strict_gate_and_global_veto(self):
        cfg = dict(min_ratio=10, diagnostic_floor_D=1e-12)
        tracks = dict(fine=dict(value=0.), coarse=dict(value=0.), alternative=dict(value=0.))

        def passed(signal, best=0., last=None):
            values = dict.fromkeys(("main", "short", "large", "previous", "last"), signal)
            if last is not None:
                values["last"] = last
            return assess(cfg, tracks, values, [best, 0., 0.])["passes"]

        self.assertTrue(passed(13e-12))
        self.assertFalse(passed(9.997e-12))
        self.assertFalse(passed(13e-12, best=-2e-12))
        self.assertFalse(passed(-13e-12))
        self.assertFalse(passed(13e-12, last=11e-12))


if __name__ == "__main__":
    unittest.main()
