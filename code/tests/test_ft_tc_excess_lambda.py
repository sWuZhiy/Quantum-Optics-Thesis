"""Direct atomic trace and archived interval checks for the two-mode example."""
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_excess_lambda import ROOT, I, at, endpoints, fmt, scaled, second, state

RUN = ROOT/"results/runs/2027-01-02-ft-tc-excess/lambda/verified.json"


def trace(t,x,y):
    mat = np.array([[0,0,np.sqrt(x)],[0,.1,np.sqrt(y)],
                    [np.sqrt(x),np.sqrt(y),1]])
    return np.exp(-np.linalg.eigvalsh(mat)/t).sum()


class LambdaTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = json.loads(RUN.read_bytes())

    def test_atomic_trace(self):
        for t in (.045,.115,.22):
            for x in (.001,.05,.1):
                z = state(I(scaled(str(t))),I(scaled(str(x))))[0]
                direct = trace(t,x,0)
                reduced = float(fmt(z.lo))*np.exp((np.sqrt(.25+x)-.5)/t)
                self.assertAlmostEqual(direct/reduced,1,places=12)
                for y in (.25*x,.75*x,x):
                    self.assertLess(trace(t,x-y,y),direct)

    def test_endpoint_and_derivative_signs(self):
        self.assertEqual(self.doc['orientation'],endpoints())
        for name,limit in (("P",".11421575"),("heat",".11442446")):
            v=self.doc["peaks"][name]
            a,b=map(scaled,v["T"])
            self.assertLess(abs(scaled(limit)-a),scaled(".00000001"))
            self.assertLess(b-a,scaled(".00000000001"))
            for side,point in ((1,a),(-1,b)):
                r = at(point)
                self.assertEqual(side,r[name+"1"].sign())
                self.assertEqual([p.sign() for p in second(I(point),r["x"])],[-1,-1])
                self.assertEqual(r["heat"].sign(),1)
                self.assertEqual(r["P"].sign(),1)

    def test_curve_derivatives(self):
        t=scaled(".115")
        h=scaled(".000001")
        left,mid,right=(at(v) for v in (t-h,t,t+h))
        for name,bound in zip(("P","heat"),second(I(t),mid["x"])):
            for key,derivative in [(name,mid[name+"1"]),(name+"1",bound)]:
                slope=(right[key].lo-left[key].lo)/(2*h)
                self.assertAlmostEqual(slope,float(fmt(derivative.lo)),places=7)

    def test_coverage(self):
        self.assertTrue(self.doc["passed"])
        for k,v in self.doc["hashes"].items():
            self.assertEqual(hashlib.sha256((ROOT/k).read_bytes()).hexdigest(),v)
        start = F(".041")
        for mode,(a,b),_,p,h in self.doc["panels"]:
            self.assertEqual(start,F(a))
            start = F(b)
            self.assertGreater(start,F(a))
            if mode=="curvature":
                self.assertGreaterEqual(F(a),F(".11"))
                self.assertLessEqual(start,F(".12"))
                self.assertLess(max(F(p),F(h)),0)
            else:
                self.assertEqual(mode,"heights")
                self.assertTrue(start<=F(".11") or F(a)>=F(".12"))
                self.assertLess(F(p),F(".057799"))
                self.assertLess(F(h),F(".017467"))
        self.assertEqual(start,F(".198"))
