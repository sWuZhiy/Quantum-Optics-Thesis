"""Check the cold exclusion against explicit spin energies with a separate implementation."""
import sys
import unittest
from pathlib import Path
from fractions import Fraction as F
import math
import numpy as np
import json

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_descent_frost import (FOLDER, Model, pt, evaluate, I, S, scaled,
                                interval, certificate, contiguous)


class Frost(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fit = Model()
        cls.cold = json.loads((FOLDER/"cold.json").read_bytes())["rows"]
        cls.output = json.loads((FOLDER/"proof.json").read_bytes())["rows"]

    def test_moment(self):
        for d,b,x in ((.38,12,.0502),(.38425,16,.042),(.39,20,.0255)):
            def real(n,x):
                q = np.diag([-1.,1.])
                m = np.eye(2)
                def op(t):
                    v = np.array([1.])
                    for a in t:
                        v = np.kron(v,a)
                    return v
                sz = [op([m]*j+[q]+[m]*(n-j-1)) for j in range(n)]
                spins = [op([m]*j+[m[::-1]]+[m]*(n-j-1)) for j in range(n)]
                a = sum(-.2*sz[k]@sz[k-1]+d*sz[k]/2+np.sqrt(x)*spins[k]/2
                        for k in range(n))
                u = np.linalg.eigvalsh(a)
                lam = math.exp(b*.2)*(math.cosh(b*d/2)+math.sqrt(
                    math.sinh(b*d/2)**2+math.exp(-.8*b)))
                price = 1/(4*(.8+d))
                return np.expm1(np.logaddexp.reduce(-b*u)-n*(math.log(lam)+b*x*price))/(n*b*x)
            v,w = self.fit.series(pt(str(d)),pt(str(b)))
            def approx(c,j=0):
                h = evaluate(c,pt(str(x)),pt(str(b)),j)
                return (h.lo+h.hi)/(2*S)
            self.assertAlmostEqual(approx(v),real(7,x),places=12)
            self.assertAlmostEqual(approx(w),real(6,x)-real(7,x),places=12)
            dx = .00002
            self.assertAlmostEqual(approx(v,1),(real(7,x+dx)-real(7,x-dx))/(2*dx),places=8)

    def test_cold_bands(self):
        contiguous(self.output,"delta",scaled(".38"),scaled(".39"))
        for i,(r,z) in enumerate(zip(self.cold,self.output,strict=True)):
            self.assertEqual(r["delta"],z["delta"])
            self.assertGreater(F(r["reserve"]),F("1e-6"))
            contiguous(z["bands"],"beta",12*S,20*S)
            for v in z["bands"]:
                self.assertGreater(F(v["reserve"]),F("7.7e-10"))
                self.assertLess(F(v["second"]),0)
                self.assertLessEqual(F(v["r"]),F(".05"))
            if i%101==0 or i==399:
                val = certificate(self.fit,I(*(scaled(w) for w in r["delta"])),I(12*S,20*S),
                                  interval(F(r["trial"])),interval(F(r["threshold"])))
                self.assertEqual([val],z["bands"])

    def test_synthetic_spectral_loss(self):
        # For nonnegative spectra the normalized seventh trace is exactly one.
        for rem in ([.027],[.013,.014,.015],[.007]*16):
            values = np.array([1.,*rem])
            a = values/(values**7).sum()**(1/7)
            eps = (a**6).sum()-1
            r = .04
            self.assertLess(11*eps,.1**6)
            self.assertLess(eps/(1-.1),r**6)
            self.assertLessEqual(1-a[0]**7,r*eps/(1-r)+1e-15)


if __name__ == "__main__":
    unittest.main()
