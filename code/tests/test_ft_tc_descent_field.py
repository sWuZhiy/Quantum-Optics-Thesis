"""Independent checks of the low-field pressure, temperature, and field joins."""
import json
import math
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_descent_cold import BASE
from ft_tc_descent_field import (CORE, Family, Section, TEMP, box, evaluate,
                                 optical_slope, pt, scaled, contiguous, S)
from ft_tc_descent_cover import support, LEFT, RIGHT
from ft_tc_descent_heat import upper
import ft_tc_descent_far as far
from ft_tc_return_mechanism_ring import Spectrum


def read(name):
    return json.loads((BASE / (name + ".json")).read_bytes())


def dense(n, d, h):
    a = np.zeros((2**n, 2**n))
    for i in range(2**n):
        for j in range(n):
            a[i, i] += d * ((i >> j) & 1)
            a[i, i] += .4 * (((i >> j) ^ (i >> ((j+1) % n))) & 1)
            a[i, i ^ (1 << j)] = -.5*h
    return a


class Descent(unittest.TestCase):
    def test_cold(self):
        a = read("field/cold")
        self.assertLess(float(a["uniform"]["absQ"]), .0000122)
        for k in [0, 199, 399]:
            row = a["rows"][k]
            h, v = F(row["h"]), row["vector"]
            norm = sum(t*t for t in v)
            flips = sum(t*v[i ^ (1 << j)] for i,t in enumerate(v) for j in range(8))
            for d, l, m in zip(*(map(F,row[q]) for q in ["delta","E7","slope"]),strict=True):
                diag = sum(t*t*(d*i.bit_count()+F(2,5)*(
                    i ^ (((i << 1) & 255) + (i >> 7))).bit_count()) for i,t in enumerate(v))
                ray = (diag - h*flips/2) / norm
                self.assertGreater(l-ray,m*h*h)
                self.assertGreater(m,F(1,4)/(d+F(".8")))
                self.assertAlmostEqual(float(l),np.linalg.eigvalsh(
                    dense(7,float(d),float(h)))[0],places=11)
                self.assertAlmostEqual(float(ray),np.linalg.eigvalsh(
                    dense(8,float(d),float(h)))[0],places=8)

    def test_far_ring(self):
        label, b, x = "0.38", 8, .085
        z = far.ring(far.table(label),label,far.point(str(b)))
        values = [a.lo/S for a in z]
        approx = x*np.polynomial.polynomial.polyval(x,values)
        a = far.transfer(far.point(str(b)),far.point(label))[0].lo/S
        q = math.exp(-b*.38)
        w = math.exp(-b*1.18/2)
        lam = 1+2*w*w/(1-q+math.sqrt((1-q)**2+4*w*w))
        def trace(h):
            return np.exp(-b*np.linalg.eigvalsh(dense(5,.38,h))).sum()
        expected = math.expm1(5*b*a*x)-(trace(math.sqrt(x))-trace(0))/lam**5
        self.assertAlmostEqual(approx,expected,places=12)
        self.assertGreater(approx+math.exp(5*b*a*x)*5*x*b*16e-6,0.)

    def test_independent_ring(self):
        # ED is a diagnostic only. Neither finite n nor a field interpolant is a bound.
        family = Family()
        ring = Spectrum(10,.38,.09,16)
        for t in (".12",".15",".165"):
            s = Section(family,pt(".38")).on(pt(t))
            a = evaluate(s)
            b = ring.arc(float(t))
            a["Pt"] = optical_slope(s,a)
            for key,tol in dict(P=3e-7,Q=3e-8,Pt=2e-5).items():
                self.assertLess(abs(.5*(a[key].hi+a[key].lo)/S-b[key]),tol)
            self.assertTrue(0 < a["x"].lo <= a["x"].hi < CORE.hi)
            self.assertGreater(a["outside"].lo,0)

    def test_joins(self):
        witness = read("field/witness")
        data = read("field/cover")
        outer = read("outer/far")
        heat = read("outer/heat")
        self.assertEqual(heat["product_bound"],upper())
        self.assertEqual(heat["beta"],["0","9/2"])
        self.assertEqual(outer["beta"],["4.5","12"])
        self.assertEqual(outer["x_min"],"0.085")
        self.assertEqual(12,read("field/cold")["beta_min"])
        for item in [witness,data]:
            contiguous(item["rows"],"delta",scaled(".38"),scaled(".39"))
        for s in data["rows"]:
            contiguous(s["cells"],"T",TEMP.lo,TEMP.hi)
            for a in s["cells"]:
                t = box(a["T"])
                self.assertGreaterEqual(box(a["v"]).lo,support(box(s["delta"]),t.inv()))
                for k in ["curvature","outside","top","gv"]:
                    self.assertGreater(F(a[k]),0)
                if t.lo < RIGHT:
                    self.assertLessEqual(t.hi,RIGHT)
                    self.assertLess(box(a["Q"]).mag(),scaled(s["Qmin"]))
                if t.hi > LEFT:
                    self.assertGreaterEqual(t.lo,LEFT)
                    if "Pt" in a:
                        self.assertLess(box(a["Pt"]).hi,0)
                    else:
                        self.assertGreaterEqual(t.lo,RIGHT)
                        self.assertLess(F(a["P_upper"]),F(s["P0min"]))

    def test_windows(self):
        data = read("field/windows")
        contiguous(data["rows"],"delta",scaled(".38"),scaled(".398"))
        self.assertEqual(min(F(s["early"][0]) for s in data["rows"]),F(data["positive"]))
        self.assertEqual(max(F(s["late"][1]) for s in data["rows"]),F(data["negative"]))
        self.assertGreater(F(data["positive"]),F(".00003169"))
        self.assertLess(F(data["negative"]),-F(".00028955"))


if __name__ == "__main__":
    unittest.main()
