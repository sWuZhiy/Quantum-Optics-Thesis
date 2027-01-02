"""Check the two common temperature windows using exact rationals."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_return_windows import FIELD,PREV,upper,admit,pt


def read(path):
    return json.loads(path.read_bytes())


class TwoWindows(unittest.TestCase):
    def test_coverage_and_slack(self):
        data = read(FIELD/"windows.json")
        self.assertTrue(data["passed"])
        self.assertEqual(data["early"],["0.136","0.1362"])
        self.assertEqual(data["late"],["0.1418","0.142"])
        a,b = F(data["lower"]),F(data["upper"])
        self.assertGreater(min(a,-b),F(".00001"))
        end = F(".39")
        for row in data["rows"]:
            start,stop = map(F,row["delta"])
            self.assertEqual(start,end)
            self.assertGreater(stop,start)
            self.assertGreaterEqual(F(row["early"][0]),a)
            self.assertLessEqual(F(row["late"][1]),b)
            self.assertLess(F(row["slope"][1]),0)
            if row.get("refined"):
                edge=start
                for cell in row["refined"]:
                    self.assertEqual(F(cell["delta"][0]),edge)
                    edge = F(cell["delta"][1])
                    self.assertGreaterEqual(F(cell["E"][0]),a)
                self.assertEqual(edge,stop)
            end = stop
        self.assertEqual(end,F(".398"))

    def test_mean_value_and_bad_data(self):
        row = read(PREV/"near/across.json")["rows"][0]
        bounds = upper(row)
        slope = min(F(c["Pt"][0]) for c in row["cells"] if F(c["T"][1])<=F(".142"))
        self.assertLessEqual(F(bounds["early"][0]),F(row["at136"][0])+slope/5000)
        self.assertGreaterEqual(F(bounds["late"][1]),F(row["at142"][1])-slope/5000)
        with self.assertRaises(ArithmeticError):
            admit(pt(".00001"),pt("-.00002"))
        with self.assertRaises(ArithmeticError):
            admit(pt(".00002"),pt("0"))
