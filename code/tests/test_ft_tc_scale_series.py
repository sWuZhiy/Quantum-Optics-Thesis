"""Off-grid, stationary, and sign checks for the two entry thresholds."""
import json
from pathlib import Path
import sys
import unittest
from fractions import Fraction

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_scale_field import Field, I, D, T, X, N, power, response, weights, rem, box, point
from ft_tc_scale_series import ends, row, width, compare_prior
from ft_tc_scale_fold import high_order
from ft_tc_enclosure import S, scaled
from ft_tc_sextic_box import sextic_box

RUN=Path(__file__).resolve().parents[2]/"results/runs/2027-01-01-ft-tc-scaling"


class SeriesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.field=json.loads((RUN/"field.json").read_bytes())
        cls.engine=Field(cls.field)
        cls.data=json.loads((RUN/"scaling.json").read_bytes())
        cls.window=json.loads((RUN/"window.json").read_bytes())

    def test_chebyshev_residual_near_endpoints(self):
        for y in ("0.999999999","-.99999998",".01"):
            t=point(y)
            a,b=Fraction(1),Fraction(y)
            for interval in weights(I(t.lo-1,t.hi+2)):
                self.assertTrue(interval.lo<=a*S<=interval.hi)
                a,b=b,2*b*Fraction(y)-a
        self.assertEqual(len(weights(point("1"))),N)
        with self.assertRaises(ArithmeticError):
            weights(point("1.0001"))

    def test_cauchy_majorant(self):
        u=point(".000113")
        r=Fraction(".0484")
        for first,fn in ((5,rem),(3,high_order)):
            for j in (0,1,2):
                part=sum((1,k,k*(k-1))[j]*Fraction(u.lo,S)**(k-j)/r**(k+1)
                         for k in range(first,first+18))
                self.assertGreaterEqual(fn(u,j).hi,S*part)
                self.assertEqual(fn(point("0"),j).hi,0)

    def test_off_grid(self):
        self.assertEqual(self.engine.audit(),self.field["audit"])
        for y in [".12008",".1264",".13095"]:
            t=point(y)
            s=self.engine.at(t)
            ref=sextic_box(t,D)
            for z,k in zip(s.jets,("a2","a4","a6")):
                self.assertEqual((z.v-ref[k]).sign(),0)
            self.assertEqual((s.jets[0].d+response(t,D).d).sign(),0)
            self.assertLess(s.rxx(I(0,X.hi)).hi,0)
        with self.assertRaises(ArithmeticError):
            self.engine.at(I(T.lo-1))

    def test_stationary_replay(self):
        data=self.data
        end=ends(self.engine,self.window["thresholds"]["example"])
        self.assertEqual(end,data["ends"])
        for r in data["rows"]:
            if r["tag"] in ("1e-13","prior"):
                self.assertEqual(dict(tag=r["tag"],**row(self.engine,end,box(r["g"]),r["end"])),r)
        self.assertGreater(compare_prior(data["rows"])["Q"],2000)
        with self.assertRaises(ArithmeticError):
            row(self.engine,end,point(".54776"),0)

    def test_two_orientations(self):
        for i,edge in enumerate(self.data["ends"]):
            data={r["tag"]:r for r in self.data["rows"] if r["end"]==i}
            for k in ("phi","Q","gap"):
                err=data["1e-12"]["relative_error"][k]
                self.assertLess(box(err["next"]).mag()*1000,box(err["leading"]).mag())
                self.assertLess(width(box(edge["A_"+k])),scaled("1e-28"))
                r=data["1e-14"]
                trial=-box(r["relative_error"][k]["leading"])/box(r["delta"])
                self.assertLess((trial/box(edge["b_"+k])-1).mag(),scaled("1e-6"))
        self.assertNotIn("next",next(r for r in self.data["rows"]
                         if r["end"]==0 and r["tag"]=="1e-5")["relative_error"]["gap"])


if __name__=="__main__":
    unittest.main()
