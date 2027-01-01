"""Independent positive-kernel and window checks for the oscillator projection."""
import math
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import expm_multiply

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))

import ft_tc_low_fock as f
from ft_tc_low_resolution import mass, run
from ft_tc_upper_join import verified

RUN = ROOT/"results/runs/2027-01-01-ft-tc-lower"


def terminal_sum(n,r,temp):
    k = np.arange(r,n-r+1)
    a = np.sqrt((k[1:]-r)*(n-r-k[:-1]))
    x = diags(a,1,shape=(len(k),len(k)))
    x = x+x.T
    m = np.arange(30)
    v = diags(np.sqrt(m[1:]),1)
    h = (kron(diags(m-9.5*(m==29)),eye(len(k)))
         +kron(eye(30),diags(.4001*k+.8*((k>0)&(k<n))))
         -(.548/math.sqrt(n))*kron(v+v.T,x))
    state = np.zeros(h.shape[0])
    state[-len(k):] = 1
    return state@expm_multiply((-h/temp).tocsr(),state)


class PhotonProjection(unittest.TestCase):
    def test_independent_symmetric_envelope(self):
        for row in verified(RUN/"fock.json")["rows"]:
            for block in row["sectors"]:
                for t,hi in zip((.125,.131),block["upper"],strict=True):
                    ratio = terminal_sum(row["N"],block["r"],t)/float(hi)
                    self.assertLess(ratio,1)
                    self.assertGreater(ratio,0.)
                    if float(hi)>1e-60:  # exclude sectors below one unit of the fixed-point grid
                        self.assertGreater(ratio,.999)

    def test_outward_replay(self):
        record = verified(RUN/"fock.json")["rows"][-1]
        self.assertEqual(record["N"],10)
        edge,terms = f.terminal(10,0,125)
        self.assertEqual(record["sectors"][0]["upper"][0],f.fmt(edge.hi))
        self.assertEqual(record["sectors"][0]["terms"][0],terms)
        self.assertLess(float(record["upper"]["trace_distance"]),7.49e-8)
        self.assertLess(float(record["upper"]["photon_density"]),2.18e-7)

    def test_mass_vacuum(self):
        a = np.diag([1.,0.,0.])
        n,phi = 8,.0092
        v = mass(a,n,phi,16)
        c = math.sqrt(2*n)*phi
        expected = [.5*(math.erf(c*(x+.1))-math.erf(c*(x-.1)))
                    for x in (0,1,1/math.sqrt(3))]
        np.testing.assert_allclose(v,expected,atol=1e-15,rtol=0)

    def test_error_budget(self):
        rows = run(RUN)["rows"]
        saved = verified(RUN/"resolution.json")["rows"]
        for a,b in zip(rows,saved,strict=True):
            self.assertGreater(a["minimum_number_difference"],5.5e-4)
            for u,v in zip(a["points"],b["points"],strict=True):
                self.assertLess(u["ratio_range"][1],1.008)
                np.testing.assert_allclose(u["mass"],v["mass"],rtol=1e-12)


if __name__=="__main__":
    unittest.main()
