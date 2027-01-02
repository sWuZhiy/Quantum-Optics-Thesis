"""Verify the coverage of the saved fixed-field exclusions without the interval kernel."""
import json
from fractions import Fraction as F
from pathlib import Path
import unittest

FOCUS=Path(__file__).resolve().parents[2]/"results/runs/2027-01-02-ft-tc-descent/field/focus.json"


class FocusChecks(unittest.TestCase):
    def test_extrema(self):
        if not FOCUS.is_file():
            self.skipTest("large run outputs not present")
        doc=json.loads(FOCUS.read_bytes())
        self.assertTrue(doc["passed"])
        self.assertEqual([F(s["delta"]) for s in doc["rows"]],[F(152+j,400) for j in range(5)])
        for r in doc["rows"]:
            times={}
            for key in ("P","Q"):
                panel=r[key]
                lo,hi=((F(1,12),F(".128")) if key=="P" else (F(".142"),F(2,9)))
                ref=F(panel["trial"][0])
                self.assertGreater(ref,0)
                self.assertTrue(lo<F(panel["anchor"])<hi)
                end=None
                keep=[]
                for c in panel["cells"]:
                    start,stop=map(F,c["T"])
                    self.assertLess(start,stop)
                    if end is None:
                        self.assertLessEqual(start,lo)
                    else:
                        self.assertEqual(end,start)
                    end=stop
                    if "below" in c:
                        self.assertLess(F(c["below"]),ref)
                    elif "derivative" in c:
                        self.assertEqual(key,"P")
                        d,e=map(F,c["derivative"])
                        self.assertTrue(d<=e and (d>0 or e<0))
                    else:
                        self.assertLessEqual(stop-start,F(1,32000))
                        self.assertGreater(F(c["Q"][0]),0)
                        self.assertGreaterEqual(F(c[key][1]),ref)
                        keep.append((start,stop))
                self.assertGreaterEqual(end,hi)
                self.assertEqual(len(keep),panel["kept"])
                times[key]=(keep[0][0],keep[-1][1])
                self.assertEqual(times[key],tuple(map(F,panel["bounds"]["T"])))
            pl,ph=times["P"]
            ql,qh=times["Q"]
            self.assertEqual((ql-ph,qh-pl),tuple(map(F,r["distance"])))
            self.assertGreater(ql-ph,F(".04"))
