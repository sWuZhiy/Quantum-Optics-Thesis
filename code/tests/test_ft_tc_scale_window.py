"""Check the thermal entry window, field restrictions and failure cases."""
import copy
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
import ft_tc_scale_window as w
from ft_tc_enclosure import scaled
from ft_tc_bridge_thermal import box,point


class DoubleThresholdTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cold,cls.summary = w.read_prior()

    def test_order_at_reference_slice_and_merger(self):
        data = w.thresholds(self.summary)
        pair = data["example"]
        lo,hi = box(pair["g_lower"]),box(pair["g_upper"])
        touch = box(data["touch"]["g"])
        self.assertTrue(w.G.lo < lo.lo < lo.hi < touch.lo < touch.hi < hi.lo < hi.hi < w.G.hi)
        self.assertLess(box(pair["T_minus"]).hi, box(pair["T_plus"]).lo)
        self.assertTrue(w.G.lo < box(data["g_envelope"]).lo < box(data["g_envelope"]).hi < w.G.hi)
        bad = copy.deepcopy(self.summary)
        row, = [v for v in bad["widths"] if v.get("delta")=="0.40024"]
        row["left"],row["right"] = row["right"],row["left"]
        with self.assertRaises(ArithmeticError):
            w.thresholds(bad)

    def test_temperature_plan_and_guards(self):
        data = w.temperature_plan()
        self.assertEqual([box(r).sign() for r in data["m"]], [-1,1,1,-1])
        self.assertGreater(min(map(scaled,data["positive_min"].values())), 0)
        self.assertLess(box(data["tail_start"]).hi, scaled(w.EDGES[-1]))
        with self.assertRaises(ArithmeticError):
            w.temperature_plan(g=point(".54769"))

    def test_contour_and_full_small_field(self):
        topo = w.topology(self.cold,self.summary["folds"]["touch"])
        mono = w.monotonicity(self.cold,topo)
        self.assertGreater(box(mono["R_T"]).lo,scaled(".00037"))
        self.assertGreater(scaled(mono["contour"]["zero_gap"]),0)
        self.assertGreater(scaled(mono["confinement_slack"]),0)
        with self.assertRaises(ArithmeticError):
            w.contour(ts=box([".1196",".14"]))
        with self.assertRaises(ArithmeticError):
            w.confinement(self.cold,w.TS.inv(),point(topo["deficit"]),point(".00010"))

    def test_reject_gaps_and_wrong_certificates(self):
        bad = copy.deepcopy(self.cold)
        bad["coverage"][0]["fields"].pop(0)
        with self.assertRaises(ArithmeticError):
            w.confinement(bad,w.TS.inv(),point(".000001"))
        bad = copy.deepcopy(self.cold)
        bad["topology"]["tiles"][1]["partial"][0] = "0"
        with self.assertRaises(ArithmeticError):
            w.topology(bad,self.summary["folds"]["touch"])


if __name__=="__main__":
    unittest.main()
