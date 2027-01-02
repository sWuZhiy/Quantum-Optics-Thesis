"""Uniform MPS checks against the soluble spectrum, overlapping blocks and archived bands."""
from pathlib import Path
import json
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_descent_tangent import (ground, gap, tangent, ROOT, probe)
from ft_tc_descent_dispersion import predict


class Uniform(unittest.TestCase):
    path = ROOT / "results/runs/2027-01-02-ft-tc-descent/tangent"

    def test_paramagnet(self):
        h = .8
        q,s,m = ground(0.,h,4)
        self.assertLess(q["res"],1.e-11)
        t = tangent(s,m,0.,h)
        for k in np.linspace(.0,np.pi,9):
            z,r = gap(t,k)
            self.assertLess(r,1.e-11)
            self.assertAlmostEqual(z,np.sqrt(.16+h*h-.8*h*np.cos(k)),places=6)
            self.assertAlmostEqual(z,gap(t,-k)[0],places=10)

    def test_folded_point(self):
        d,h = .147693,.65424057
        q,s,m = ground(d,h,4)
        self.assertAlmostEqual(q["p"],.11674869,places=7)
        self.assertAlmostEqual(q["sx"],.7137967,places=5)
        # At k=0, a blocked insertion can represent a sum of all one-site positions.
        vals = [gap(tangent(s,m,d,h,n))[0] for n in (1,2,3)]
        self.assertTrue(vals[1]<vals[0] and vals[2]<vals[0])
        self.assertAlmostEqual(vals[2],.52213,places=5)
        a,r,c = s
        self.assertLess(np.linalg.norm(a*c-c[:,None]*r),1.e-10)

    def test_mixed_response(self):
        q = probe(.15,6)
        self.assertTrue(.0035<q["B"]<.0036)
        self.assertTrue(1.20<q["L"]<1.22)
        self.assertAlmostEqual(q["B"],q["B2"],places=6)
        self.assertLess(abs(q["rows"][0]["f"]),1.e-11)
        self.assertLess(probe(.145,6)["B"],0.)

    def test_rebuild_band(self):
        rows = json.loads((self.path/"dispersion.json").read_bytes())["rows"]
        for r in rows:
            a = r["ground_and_band"]
            self.assertAlmostEqual(sum(a["weights"]),1.)
            y = predict(a)
            for k in ("tp","tr","log10_K","scaled_quotient","scaled_height"):
                self.assertAlmostEqual(y[k],r["prediction"][k],places=5)
            if y["delta"]<.148:
                self.assertLess(abs(y["width"]-1),.001)
                self.assertLess(abs(y["scaled_quotient"]-1),.001)
                self.assertLess(abs(y["scaled_height"]-1),.001)

    def test_frozen_field_is_detected(self):
        data = json.loads((self.path/"tangent.json").read_bytes())
        self.assertLess(data["fixed"]["B"],0.)
        self.assertTrue(all(t["low"]["B"]<0<t["high"]["B"] for t in data["boundary"]))


if __name__ == "__main__":
    unittest.main()
