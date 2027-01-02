"""Physical signs and independent finite-chain limits for the review run."""
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_review_baseline import endpoints, value, sign_changes, ROOT, DIRECT, temperature
from ft_tc_review_quartic import isolate, certify, tube, I, scaled, TILES
from ft_tc_review_witness import far, Fredholm, TRACES, pt, STATIONS

RUN = ROOT/"results/runs/2027-01-02-ft-tc-review"


def read(name):
    return json.loads((RUN/(name+".json")).read_bytes())


class ReviewChecks(unittest.TestCase):
    def test_two_positive_roots(self):
        poly = [0,2,-3,1]
        self.assertEqual(sign_changes(poly),2)
        self.assertLess(value(poly,F(3,2)),0)
        a,b = endpoints(poly,F(3,2))
        self.assertLess(a,1)
        self.assertGreater(b,2)
        with self.assertRaises(ArithmeticError):
            endpoints([0,3,4,1],F(21,10))

    def test_two_neighbour_zero(self):
        bracket = isolate()
        self.assertLess(F(bracket["checks"][0]["F"][1]),0)
        self.assertGreater(F(bracket["checks"][1]["F"][0]),0)
        row = json.loads(TILES.read_bytes())["segments"][327]
        t,z = (I(*map(scaled,row[k])) for k in ("t","z"))
        tube(t,z)
        out = []
        certify(t,z,0,out)
        self.assertGreater(F(out[0]["along"][0]),0)
        self.assertGreater(F(out[0]["F_T"][0]),0)

    def test_baseline_signs(self):
        data = read("peaks/baseline")
        for r in data["rows"]:
            poly = r["determinant"]
            self.assertEqual(sign_changes(poly),2)
            self.assertLess(value(poly,F(r["trial"])),0)
            self.assertTrue(all(value(poly,F(x))>0 for x in r["x"]))
        anchor = temperature(json.loads(DIRECT.read_bytes()),data["rows"][0])
        self.assertEqual(anchor,data["anchor"])
        self.assertGreater(F(anchor["maximum_thermal"]["B"][0]),F(".6985"))
        self.assertLess(F(anchor["joint_thermal"][1]),F(".0041"))

    def test_six_site_pressure(self):
        # Exercise the integer expansion against the unrelated packed moments.
        d,t,_,_ = STATIONS[4]
        z = Fredholm(TRACES,d,t,"strong",8,0)
        row = read("peaks/witness")["rows"][4]
        self.assertEqual(far(z,pt(row["M"][0])),row["far"])
        for v in read("peaks/witness")["rows"]:
            a,b = map(F,v["excess"])
            self.assertEqual((a>0,b<0), (F(v["T"])<F(".13"),F(v["T"])>F(".14")))

    def test_provenance(self):
        checked = {}
        for p in RUN.rglob("*.json"):
            data = json.loads(p.read_bytes())
            self.assertTrue(data["passed"])
            for name,h in data["hashes"].items():
                if name not in checked:
                    checked[name] = hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                self.assertEqual(h,checked[name],name)
        self.assertGreater(len(checked),50)


if __name__=="__main__":
    unittest.main()
