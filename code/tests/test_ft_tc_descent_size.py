"""Closed-gate, source and integrated confidence checks for calibrated votes."""
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))
from ft_tc_descent_size import (classify,thresholds,pt,box,verified,combine,
                                 lower,shots,GATE,GAIN,fmt,S)
RUN = ROOT/"results/runs/2027-01-02-ft-tc-descent/size"


def verify_budget(test,row):
    a,b,z = [pt(row[k]) for k in ("correct","wrong","total")]
    test.assertTrue(min(a.lo,b.lo)>0 and max(a.hi,b.hi)<=z.lo)
    if a.lo>b.hi:
        diff = a.sqrt()-b.sqrt()
        rate = lower(diff*diff/z)
        test.assertEqual(fmt(rate.lo),row["rate"])
        test.assertEqual(shots(rate),row["budget"])
    else:
        test.assertIsNone(row["budget"])


class Windows(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.info = verified(RUN/"windows.json")

    def test_detector_without_state_label(self):
        p = ".005337733"
        self.assertEqual(classify([".039",".06","-.073"],p,296,6),0)
        self.assertEqual(classify([".041","-.043","-.075"],p,296,6),-1)
        self.assertEqual(classify(["-.074",".076","-.042"],p,296,6),1)
        self.assertEqual(classify(["-.040",".074"],p,296,6),0)
        self.assertRaises(ArithmeticError,thresholds,pt(p),334,6)
        self.assertRaises(ArithmeticError,thresholds,pt(p),296,0)

    def test_joint_error_and_controls(self):
        docs = self.info["records"]
        rows = combine(docs)
        self.assertEqual(rows,self.info["designs"])
        for row in rows:
            limits = []
            for t in (self.info["first"],row["second"]):
                v = docs[t]["votes"][str(row["index"])]
                fine = v["fine"]
                limits.append(fine["edges"])
                verify_budget(self,fine)
                self.assertEqual(fine["panels"],2*v["coarse"]["panels"])
                self.assertGreaterEqual(F(fine["majority"]),F(v["coarse"]["majority"])-F("1e-14"))
            self.assertEqual(*limits)
            if row["certified"]:
                self.assertLessEqual(F(row["error"]),F(".01"))
        self.assertFalse(rows[1]["certified"])
        self.assertFalse(rows[2]["retains_both"])
        self.assertTrue(rows[3]["certified"])

    def test_noiseless_support(self):
        q = self.info
        p0 = box(q["P0"])
        for t,s in q["records"].items():
            r = s["reference"]
            self.assertEqual((box(r["P"])-p0).sign(),r["side"])
            self.assertLess(box(r["g"]).lo,box(r["g_star"]).lo)
            self.assertGreater(box(r["g"]).hi,box(r["g_star"]).hi)
            for key,record in s["votes"].items():
                design = q["designs"][int(key)]
                if not design["retains_both"]:
                    continue
                a,b = map(box,record["fine"]["edges"])
                amp = box(r["P"]).sqrt()
                if t==q["first"]:
                    self.assertGreater((amp*(1-GAIN)).lo,b.hi)
                else:
                    self.assertGreater((amp*(1-GAIN)).lo,GATE.hi)
                    self.assertLess((amp*(1+GAIN)).hi,a.lo)


class LowerField(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.q = verified(RUN/"low.json")

    def test_eight_site_trial(self):
        import numpy as np
        record = self.q["cold"]
        bits = np.arange(256)
        mask = 1<<np.arange(8)
        spin = 2*((bits[:,None]&mask)>0).astype(float)-1
        zz = (spin*np.roll(spin,1,axis=1)).sum(axis=1)
        diag = .2*(8-zz)+.19*(8+spin.sum(axis=1))
        h = float(F(record["h"]))
        v = np.array(record["vector"],dtype=float)
        mv = diag*v-.5*h*v[bits[:,None]^mask].sum(axis=1)
        ray = v@mv/(v@v)
        m = (float(F(record["E7"]))-ray)/(h*h)
        self.assertAlmostEqual(float(F(record["M"][0])),m,places=11)
        self.assertEqual(len(record["checks"]),5)

    def test_merged_detector(self):
        from ft_tc_descent_size_low import classify as classify38
        self.assertEqual(classify38(["-.0496",".02","-.07"],".010635",".049",520),-1)
        self.assertEqual(classify38([".0496",".104","-.12"],".010635",".049",520),1)
        self.assertEqual(classify38(["-.05",".105"],".010635",".049",520),0)
        self.assertRaises(ArithmeticError,classify38,[],".010635",".055",520)

    def test_all_bounds(self):
        di = self.q
        p0 = box(di["cold"]["P0"])
        self.assertTrue(p0.lo<pt(".010635").lo<p0.hi)
        for record in di["records"]:
            ref = record["ref"]
            self.assertEqual((box(ref["P"])-p0).sign(),ref["side"])
            self.assertTrue(box(ref["g"]).lo<box(ref["g_star"]).lo)
            self.assertTrue(box(ref["g_star"]).hi<box(ref["g"]).hi)
        for pair in di["pairs"]:
            rows = [q["layers"][1]["rows"][pair["index"]] for q in di["records"]]
            self.assertEqual(rows[0]["edges"],rows[1]["edges"])
            for row in rows:
                verify_budget(self,row)
                self.assertGreater(F(row["ideal_slack"]),0)
                self.assertGreater(F(row["tail"]),0)
            if "shots" in pair:
                self.assertEqual([q["budget"]["count"] for q in rows],pair["shots"])
                self.assertLess(F(pair["error"]),F(".01"))
        self.assertTrue(any(k["N"]<=1000000 and "shots" in k for k in di["pairs"]))
