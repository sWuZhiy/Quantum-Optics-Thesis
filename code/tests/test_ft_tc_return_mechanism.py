"""Cross-check the two response calculations and the return threshold."""
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))

from ft_tc_return_mechanism import (CROSS, box, contiguous, far, point, verified)
from ft_tc_return_mechanism_ring import (Spectrum, integrator, response, trace)
from ft_tc_scaleup_field_rings import levels


RESULT = ROOT/"results/runs/2027-01-02-ft-tc-return/mechanism"


class Threshold(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.record = verified(RESULT/"crossing.json")

    def test_coverage(self):
        r = self.record
        self.assertTrue(r["passed"])
        self.assertEqual(far(),r["far"])
        contiguous(r["cells"],"delta",point(".398").lo,point(".4").hi)
        self.assertGreater(box(r["cells"][0]["K"]).lo,0)
        for row in r["cells"]:
            for key,sign in (("dP0",-1),("Rxx",-1),("dK",1),("dW",-1),("dH",1)):
                self.assertEqual(box(row[key]).sign(),sign)
            if box(row["delta"]).lo>=point(".3985").lo:
                self.assertGreater(box(row["fraction"]).lo,point(".93").hi)

    def test_witness(self):
        q = self.record["crossing"]
        self.assertEqual(q["delta"],CROSS.pair())
        for w,end,sign in zip(q["witnesses"],q["delta"],(-1,1),strict=True):
            self.assertEqual(w["delta"],[end,end])
            self.assertEqual((box(w["P"])-box(w["P0"])).sign(),sign)
        self.assertGreater(box(q["motion_fraction"]).lo,point(".9544").hi)
        self.assertGreater(box(q["return_minus_Q_slope"]).lo,point("7.6").hi)
        at_heat = {k:box(v) for k,v in q["Q"].items()}
        zeta = at_heat["T"]*at_heat["Pt_fixed_g"]/at_heat["P"]
        equilibrium = (zeta-1)*at_heat["ds"]
        self.assertGreater(zeta.lo,point("7831.5").hi)
        self.assertLess(zeta.hi,point("7831.7").lo)
        self.assertGreater(equilibrium.lo,point(".068111").hi)
        self.assertLess(equilibrium.hi,point(".068113").lo)
        for label,sign in (("P",1),("Q",-1)):
            row = q[label]
            self.assertEqual(box(row["shift"]).sign(),sign)
            self.assertEqual(box(row["gain"]).sign(),1)
            ds = box(row["ds"])
            self.assertEqual((ds+box(row["dc"])+box(row["Qt_motion"])-box(row["Qt"])).sign(),0)
            self.assertEqual((box(row["Pt_fixed_g"])+box(row["Pt_motion"])-box(row["Pt"])).sign(),0)


class Spectra(unittest.TestCase):
    def test_integral(self):
        x,mat = integrator(8)
        for k in range(8):
            value = np.polynomial.chebyshev.chebval(2*x-1,mat@(x**k))
            self.assertLess(abs(value-x**k/(k+1)).max(),2e-14)

    def test_hellmann_feynman(self):
        n,d,x,t = 6,.23,.275,.18

        def thermal(y):
            e,w = levels(n,d,np.sqrt(y))
            e = e-e.min()
            b = w*np.exp(-e/t)
            z = b.sum()
            u = b@e/z
            p = t*np.log(z)
            return np.array([p,(p+u)/t,(b@(e-u)**2/z)/t**3])/n

        a = response(n,d,x)[2]
        eps = .00001
        central = (thermal(x+eps)-thermal(x-eps))/(2*eps)
        np.testing.assert_allclose(trace(a,t),central,atol=5e-9,rtol=1e-8)

    def test_coexistence(self):
        s = Spectrum(6,.25,.42,18)
        t,eps = .19,1e-6
        v = s.arc(t)
        self.assertLess(s.check(t),2e-10)
        for key in ("P","Q"):
            diff = (s.arc(t+eps)[key]-s.arc(t-eps)[key])/(2*eps)
            self.assertAlmostEqual(v[key+"t"],diff,places=7)
        self.assertAlmostEqual(v["dc_eq"]+v["ds"]*(1-v["zeta"]),v["Qt"],places=11)

    def test_record(self):
        doc = verified(RESULT/"ring.json")
        self.assertTrue(doc["passed"])
        for n in (8,10,12):
            d = {}
            for item in doc["roots"]:
                if item["n"]==n:
                    self.assertLess(item["last_bracket"][1]-item["last_bracket"][0],2e-8)
                    d[item["field"]] = item["d"]
            self.assertTrue(.18<d["sx"]<.2<d["dc_eq"]<.25<d["dc"]<.265)
            self.assertTrue(.3992<d["H"]<.399201)
            self.assertLess(abs(d["H"]-.39920038735),1e-8)


if __name__=="__main__":
    unittest.main()
