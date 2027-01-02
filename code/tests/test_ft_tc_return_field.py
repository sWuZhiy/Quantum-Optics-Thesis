"""Independent arithmetic, heat-trace and coverage checks."""
import copy
import json
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_return_tables import dct, roots
from ft_tc_return_nodes import sample,SOURCE
from ft_tc_return_field import (BASE,FIELD,Family,Section,G,box,pt,I,S,ONE,
                                ZERO,fast,deriv,evaluate,optical_slope,power)
from ft_tc_return_bounds import budget
from ft_tc_return_witness import FILES
from ft_tc_return_join import LOCAL,anchors
from ft_tc_crossing_fredholm import Fredholm,series,exp
from ft_tc_scale_field import weights


def read(p):
    return json.loads(p.read_bytes())


class ContinuousStrip(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = [read(p) for p in FILES+LOCAL]
        cls.family = Family()

    def test_normalization(self):
        curve = [[ONE,2*z*z-1] for z in roots(16)]
        for j,line in enumerate(dct(curve,16)):
            for k,y in enumerate(line):
                self.assertFalse((y-int(k==2*j)).sign())
                self.assertLess(y.hi-y.lo,10**8)

    def test_positive_argument_horner(self):
        y = [I((k-5)*S,(2*k-5)*S)/7 for k in range(12)]
        for x in (pt(".01"),box(["0",".025"]),box([".02",".06"])):
            for j in (0,1,2):
                self.assertEqual(fast(y,x,j).pair(),deriv(y,x,j).pair())

    def test_alias_and_moment_budget(self):
        record = read(FIELD/"majorants.json")
        self.assertEqual(budget(),record["ellipses"])
        # Recompute the same elementary symmetric functions by rational
        # substitution of beta powers, without interval Horner evaluation.
        t,d = ".125",".39"
        f = Fredholm(SOURCE,d,t,"strong",8,0,22)
        lines = sample(pt("8"),pt(d))
        for j,row in enumerate(lines,1):
            for x,y in zip(row,f.e[j][0],strict=True):
                self.assertFalse((I(*x)-y).sign())

    def test_unshifted_determinant(self):
        for t,d in ((".125",".39"),(".15",".395")):
            f = Fredholm(SOURCE,d,t,"strong",8,0,22)
            s = Section(self.family,pt(d)).on(pt(t))
            for u in (".012",".026"):
                x,v = pt(u),pt(".00002")
                m = s.alpha+v*s.t
                raw = series(f.level(m,x,ZERO),x)*exp(-8*s.b*m*x)/x
                z = s.val(x,v)
                self.assertFalse((raw-z).sign())
                self.assertLess(z.hi-z.lo,10**53)

    def test_common_witness(self):
        a = self.data[6]["rows"][0]
        c = Section(self.family,box(a["delta"]))
        for k,t in ((0,".125"),(3,".15")):
            y = evaluate(c.on(pt(t)))
            for name in ("P","Q","x","M"):
                self.assertEqual(y[name].pair(),a["checks"][k][name])
            z = read(BASE/"size/quantum.json")["records"][k//3]["main"]
            self.assertFalse((y["P"]-box(z["P"])).sign())

    def test_seams_and_defective_witness(self):
        a = anchors(self.data)
        self.assertTrue(min(map(F,a))>0)
        bad = [*self.data]
        bad[5] = copy.deepcopy(bad[5])
        bad[5]["rows"][0]["abs_Q_max"]="1"
        self.assertRaises(ArithmeticError,anchors,bad)

    def test_tracking(self):
        marks = self.data[-1]["markers"]
        self.assertEqual(len(marks),6)
        for row in marks:
            t = box(row["T"])
            s = Section(self.family,pt(row["delta"])).on(t)
            z = evaluate(s)
            self.assertLess(optical_slope(s,z).hi,0)
            for key,field in (("T","T"),("eta","eta")):
                a,b = map(float,row[key])
                self.assertTrue(a<row["rings"][-1][field]<b)


if __name__=="__main__":
    unittest.main()
