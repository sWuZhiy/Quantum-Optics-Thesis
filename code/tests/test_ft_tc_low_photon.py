"""Check the spin-cavity marginal against brute force and oscillator identities."""
import hashlib
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))
from ft_tc_low_photon import (J, marginal, density, stats, central_curvature, distance,
                              discrimination)


def reference(n,d,g,t,m):
    # No translations, no reflection, no parity blocks, direct matrix exponential.
    x = np.array([[0.,1.],[1.,0.]])
    z = np.diag([-1.,1.])
    def lift(op,i):
        return np.kron(np.kron(np.eye(2**i),op),np.eye(2**(n-i-1)))
    zs = [lift(z,j) for j in range(n)]
    hs = sum(J*zs[j]@zs[j-1]+d*zs[j]/2 for j in range(n))
    a = np.diag(np.sqrt(np.arange(1,m)),1)
    h = np.kron(a.T@a,np.eye(2**n))+np.kron(np.eye(m),hs)
    h += g/np.sqrt(n)*np.kron(a+a.T,sum(lift(x,i) for i in range(n)))
    y = expm(-h/t)
    rho = np.trace(y.reshape(m,2**n,m,2**n),axis1=1,axis2=3)
    return rho/y.trace(),-t*np.log(y.trace())


class PhotonTests(unittest.TestCase):
    def test_matrix_exponential_without_sector_symmetries(self):
        for n,m in ((3,7),(4,5),(5,3)):
            args = n,.31,.53,.23,m
            rho,f,blocks = marginal(*args)
            ref,energy = reference(*args)
            self.assertEqual(sum(u*v for u,v in blocks),m*2**n)
            np.testing.assert_allclose(rho,ref,atol=2e-13,rtol=0)
            self.assertAlmostEqual(f,energy,places=11)

    def test_geometric_and_thermal_density(self):
        n,t = 6,.41
        r,_,_ = marginal(n,.4,0,t,16)
        b = np.exp(-np.arange(16)/t)
        np.testing.assert_allclose(r,np.diag(b/b.sum()),atol=1e-14,rtol=0)
        width = 1/(4*n*np.tanh(.5/t))
        x = np.linspace(-1,1,11)
        y,v = density(r,n,x)
        expected = np.exp(-x*x/(2*width))/np.sqrt(2*np.pi*width)
        np.testing.assert_allclose(y,expected,atol=2e-12,rtol=0)
        np.testing.assert_allclose(v,-x*expected/width,atol=2e-12,rtol=0)
        self.assertAlmostEqual(central_curvature(r,n),-expected[5]/width,places=10)

    def test_mode_interference_and_parity(self):
        rho,_,_ = marginal(4,.4,.78,.125,18)
        self.assertEqual(np.max(np.abs(rho[::2,1::2])),0.)
        self.assertGreater(abs(rho[0,2]),.01)
        self.assertGreater(central_curvature(rho,4),0.)
        self.assertGreater(stats(rho,4)["peak_locations_nonnegative"][0],.6)
        x = np.linspace(-1,1,51)
        y,v = density(rho,4,x)
        np.testing.assert_allclose(y,y[::-1],atol=1e-13)
        np.testing.assert_allclose(v,-v[::-1],atol=1e-13)

    def test_discrimination_of_commuting_states(self):
        a,b = np.diag([.65,.35]),np.diag([.8,.2])
        vals = discrimination(a,b,4)
        self.assertAlmostEqual(vals["trace_distance"],.15)
        self.assertAlmostEqual(vals["root_fidelity"],np.sqrt(.65*.8)+np.sqrt(.35*.2))
        self.assertLess(vals["phi"]["total_variation"],.15)
        self.assertLess(vals["min_copies_5pct"],vals["number"]["sufficient_copies_5pct"])
        self.assertAlmostEqual(distance(a,np.diag([.65,.35,0.])),0.)

    def test_archived_states(self):
        path = ROOT/"results/runs/2027-01-01-ft-tc-lower/photon.json"
        raw = json.loads(path.read_bytes())
        for key,digest in raw["hashes"].items():
            self.assertEqual(hashlib.sha256((ROOT/key).read_bytes()).hexdigest(),digest)
        targets = [z for z in raw["rows"] if z["peak"] in ("P","Q")]
        self.assertEqual(len(targets),16)
        peaks = json.loads(path.with_name("peaks.json").read_bytes())
        cases = {r["delta"]:r for r in peaks["cases"]}
        for row in targets:
            nominal = cases[row["delta"]][row["peak"]]
            for key,value in (("g",row["g"]),("T",row["T"]),("P",row["phi_jump"]**2)):
                lo,hi = map(float,nominal[key])
                self.assertTrue(lo<=value<=hi)
            m = row["levels"]
            rho = np.zeros((m,m))
            for i,values in enumerate(row["rho_upper_same_parity"]):
                rho[i,i::2] = rho[i::2,i] = values
            np.testing.assert_allclose(rho.diagonal(),row["p_n"])
            y,_ = density(rho,row["N"],np.linspace(0,2,401))
            np.testing.assert_allclose(y,row["p_phi"],atol=1e-12,rtol=0)
            self.assertLess(row["cutoffs"][-1]["trace_change"],1e-7)
            self.assertEqual(row["peak_locations_nonnegative"],[0.])
        for pair in raw["pairs"]:
            self.assertLess(abs(pair["phi"]["total_variation"]-
                                pair["phi_fine"]["total_variation"]),1e-7)


if __name__=="__main__":
    unittest.main()
