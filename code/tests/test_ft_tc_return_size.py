"""Cross-check quadrature votes, nonzero-mode variance and the signed baseline."""
from fractions import Fraction as F
from math import erfc, sqrt
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"code/src"))

from ft_tc_return_size import (S, ZERO, pt, fmt, box, upper, lower,
    contrast, partition, probabilities, tail, shots, classify, verified)
from ft_tc_return_size_guard import classify as guarded
from ft_tc_return_size_modes import (symmetric_mass, fluctuation, zero_field_table,
                                     data, make_profile, gates)
from ft_tc_return_size_bias import asymptotic

RUN = ROOT/"results/runs/2027-01-02-ft-tc-return/size"


class QuantumReadout(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tables = {k:verified(RUN/(k+".json")) for k in ("quantum","guard","modes","bias")}

    def test_budget_endpoint_and_partition(self):
        edges = partition(pt(".16114"), 32)
        self.assertEqual((edges[0],edges[-1]), (0,S//4))
        self.assertTrue(all(a<b for a,b in zip(edges,edges[1:])))
        self.assertIn(pt(".16114").lo,edges)
        self.assertIsNone(shots(ZERO))
        for entry in self.tables["guard"]["records"]:
            for v in entry["settings"]:
                # Reconstruct the gap using the three reported mass bounds.
                a,b = (pt(v[k]).sqrt() for k in ("correct","wrong"))
                rate = lower((a-b)*(a-b)/pt(v["total"]))
                self.assertGreater(a.lo,b.hi)
                self.assertEqual(rate.pair(),pt(v["rate"]).pair())
                self.assertEqual(shots(rate), v["budget"])
                self.assertLess(F(v["budget"]["error"]), F(1,200))

    def test_quadrature_convolution(self):
        osc,free = pt(".0000000002"),pt(".000000001")
        l,r = pt(".04"),pt(".07306")
        for v in (".03999",".04001",".07305",".07306",".07309"):
            y = pt(v)
            a,b = probabilities(y,l,r,osc,free)
            p = []
            for variance in (osc,free):
                sig = sqrt(variance.lo/S)
                p.append(symmetric_mass(float(v),sig,.04)-symmetric_mass(float(v),sig,.07306))
            self.assertLessEqual(a.lo/S,p[0]+1e-12)
            self.assertGreaterEqual(b.hi/S,p[1]-1e-12)
        for j in range(13):
            self.assertGreaterEqual(tail(j*S,S).lo/S,.5*erfc(j/sqrt(2)))

    def test_calibrated_voting(self):
        p = ".005337733"
        self.assertEqual(classify([".041","-.08",".02"],p),0)
        self.assertEqual(classify(["-.08",".085",".043"],p),1)
        self.assertEqual(guarded(["-.08",".072",".073",".074"],p,".0016"),1)
        self.assertEqual(guarded(["-.072",".073",".074"],p,".0016"),0)
        self.assertEqual(guarded(["-.043",".073",".01"],p,".0016"),-1)
        self.assertRaises(ArithmeticError,guarded,[],p,".04")
        self.assertRaises(ArithmeticError,contrast,pt(".0053"),pt(".0054"),-1)

    def test_half_excess_and_anchor_enclosures(self):
        record = self.tables["quantum"]
        p0 = box(record["P0"])
        for data in record["records"]:
            row = data["main"]
            self.assertLess(box(row["g"]).lo,box(row["g_star"]).lo)
            self.assertGreater(box(row["g"]).hi,box(row["g_star"]).hi)
            p = box(row["P"])
            low,high = map(box,row["median_edges"])
            # Threshold square roots are themselves intervals. Work entirely
            # inside their two events, then bound bias at either true jump.
            gap = (p-p0)*row["side"]
            self.assertGreater(gap.lo,0)
            self.assertLessEqual((p-upper(low)*upper(low)).hi,gap.lo//2+3)
            self.assertLessEqual((lower(high)*lower(high)-p).hi,gap.lo//2+3)
            for item in row["sizes"]:
                w = item["sign"]
                a,b,c = (pt(w[k]) for k in ("correct","wrong","idle"))
                rate = lower((a.sqrt()-b.sqrt())*(a.sqrt()-b.sqrt())/(a+b+c))
                if a.lo<=b.hi:
                    rate = ZERO
                self.assertEqual(fmt(rate.lo),w["rate"])
                self.assertEqual(shots(rate),w["budget"])

    def test_frequency_tail_and_bias(self):
        t = .125
        table = zero_field_table(.39,1/t)
        self.assertEqual(fluctuation(table,t,0.,32)[1],.25/np.tanh(.5/t)-t/2)
        # Recreate the smallest pressure and response auxiliary rings, then
        # check both sides of the predicted median reversal.
        x, raw = data(8,6,(t,))
        profile,_ = make_profile(x,*raw[0],12,32,True)
        p0 = self.tables["modes"]["P0"]
        self.assertLess(gates(profile,p0,30000000)["med_excess"],0)
        self.assertGreater(gates(profile,p0,40000000)["med_excess"],0)
        slope = asymptotic(profile)
        self.assertLess(slope["K"],0)
        self.assertGreater(slope["skew"]/slope["K"],.99)
        for row in self.tables["bias"]["records"]:
            self.assertLess(abs(row["relative"]),.001)
        a = self.tables["bias"]["records"][0]["doubled"]
        self.assertFalse(next(v for v in a if v["N"]==5000000)["sign_consistent"])
        self.assertTrue(next(v for v in a if v["N"]==10000000)["sign_consistent"])
