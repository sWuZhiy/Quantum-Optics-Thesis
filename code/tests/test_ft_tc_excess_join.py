"""Cold comparison, branch-independent strict separation and input identity."""
import hashlib
import json
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))
from ft_tc_excess_ice import BASE, COST, MIN, STOP, COUNT, uniform, trial_cell
from ft_tc_excess_join import FILES, audit, LIGHT, HEAT, point


def read(k):
    return json.loads((BASE/(k+".json")).read_bytes())


class JoinedRange(unittest.TestCase):
    def test_cold_margins(self):
        d = read("near/ice")
        self.assertEqual(d["uniform"],uniform())
        self.assertEqual(len(d["rows"]),COUNT)
        self.assertGreater(min(F(r[1]) for r in d["uniform"]["bounds"]),26*STOP*COST**2)
        self.assertLess((31*(-26*point("1.17")).exp()).hi,
                        (26*point(MIN)*point(COST)/2).lo)
        for i in (0,73,159):
            _,_,_,edge,_,t,c = trial_cell(i)
            r = d["rows"][i]
            self.assertEqual((str(edge),t),(r["edge"],r["trial"]))
            self.assertEqual(json.loads(json.dumps(c)),r["checks"])

    def test_join_refuses_moved_seam(self):
        rows = [read(k) for k in FILES]
        audit(rows)
        rows[1]["T"][0] = "0.06250000001"
        with self.assertRaises(ArithmeticError):
            audit(rows)

    def test_separation(self):
        data = read("near/join")
        w = read("near/lower")
        self.assertEqual(F(data["minimum_separation"]),F(".006"))
        for row,a in zip(data["rows"],w["rows"],strict=True):
            self.assertEqual(row["delta"],a["delta"])
            for k,span in (("P",LIGHT),("Q",HEAT)):
                self.assertEqual(row[k][0]["T"][0],span.pair()[0])
                self.assertEqual(row[k][-1]["T"][1],span.pair()[1])
                for r in row[k]:
                    self.assertLess(F(r["upper"]),F(a[k][k][0]))

    def test_inputs(self):
        cache = {}
        for p in BASE.rglob("*.json"):
            d = json.loads(p.read_bytes())
            self.assertTrue(d["passed"])
            for k,h in d["hashes"].items():
                if k not in cache:
                    cache[k] = hashlib.sha256((ROOT/k).read_bytes()).hexdigest()
                self.assertEqual(cache[k],h,k)
        self.assertGreater(len(cache),80)
