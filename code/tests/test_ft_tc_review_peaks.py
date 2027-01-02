"""Check the independent open-chain diagnostic against direct small matrices."""
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_review_peaks import field_nodes, quotient, spectrum, split_peaks, station, thermal


class OpenPeakTests(unittest.TestCase):
    def test_reflection_split(self):
        for n in (3, 4):
            z = np.diag([-1., 1.])
            x = np.array([[0., 1.], [1., 0.]])
            def operators(a):
                return [np.kron(np.kron(np.eye(2**i), a), np.eye(2**(n-1-i)))
                        for i in range(n)]
            zi, xi = operators(z), operators(x)
            hz = .195*sum(zi) - .2*sum(a@b for a,b in zip(zi,zi[1:]))
            for field in (0., .178, 1.1):
                direct = np.linalg.eigvalsh(hz+.5*field*sum(xi))
                split = spectrum(n,.39,[field**2])[0]
                np.testing.assert_allclose(split,direct,rtol=0,atol=2.e-14)

    def test_thermodynamics(self):
        n = 5
        e = spectrum(n,.35,[0., .12])
        t, step = .182, 1.e-5
        r = thermal(e,t)
        deriv = (thermal(e,t+step)-thermal(e,t-step))/(2*step)
        np.testing.assert_allclose(deriv[0], r[1]/t, atol=1.e-9)
        np.testing.assert_allclose(deriv[1], r[2]+r[1]/t, atol=1.e-9)
        np.testing.assert_allclose(thermal(e,0)[0], -e[:,0])

    def test_division_and_stationary_response(self):
        grid = field_nodes(.09)
        z = grid[1:17]
        poly = quotient(z, z*(1-(z-.018)**2))
        self.assertAlmostEqual(poly(0.),1-.018**2,places=11)
        self.assertAlmostEqual(poly.deriv()(.018),0.,places=9)
        long = spectrum(7,.39,grid)
        short = spectrum(6,.39,grid)
        def at(t):
            return station(grid,long,short,t,2)
        t, h = .13, .0001
        row = at(t)
        for k in ("P","Q"):
            slope = (at(t+h)[k]-at(t-h)[k])/(2*h)
            self.assertAlmostEqual(slope,row["d"+k],delta=2.e-6 if k=="P" else 1.e-8)
        self.assertAlmostEqual(row["x"]/(16*row["g"]**2),row["P"])
        loc = split_peaks(at,[0.,.095,.11,.12,.13,.15,.16,.17,.18,.21])
        self.assertLess(loc["lift"]["fraction"], loc["joint"]["fraction"])
        self.assertLess(loc["gain_at_Q"],0)
        for name, ref in (("joint",0.),("lift",loc["P0"])):
            r = loc[name]
            self.assertAlmostEqual(r["fraction"],(r["P"]-ref)/(loc["peak_P"]-ref), delta=1.e-5)


if __name__=="__main__":
    unittest.main()
