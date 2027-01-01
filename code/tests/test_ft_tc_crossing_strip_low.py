"""Lower-field anchor, full-temperature exceptions and independent ring coefficients."""
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_bridge_thermal import response
from ft_tc_crossing_strip_low_grid import hashes, digest
from ft_tc_crossing_strip_low_local import Family, LowStrip, LowSlope, LOW
from ft_tc_crossing_strip_low_peaks import audit
from ft_tc_crossing_strip_low_direct import load, Direct
from ft_tc_crossing_strip_low_shift import issues
from ft_tc_crossing_strip_low_far import transfer
from ft_tc_crossing_strip_shift import partials
from ft_tc_enclosure import quartic_box, I, S
from ft_tc_scale_field import point, box
from ft_tc_upper_join import verified

RUN = ROOT/"results"/"runs"/"2027-01-02-ft-tc-crossing"/"strip"


class LowAnchor(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.family = Family(RUN)

    def test_stationary_fields_across_two_orders(self):
        d = I(LOW.lo)
        obj = verified(RUN/"low-direct.json")
        self.assertEqual(obj["overlap_modes"],640)
        new = Direct([[box(v) for v in row] for row in obj["curves"]])
        old = LowStrip(self.family,d)
        for s in (".067",".1258",".14",".156"):
            t = point(s)
            direct,earlier = new.arc(t),old.arc(t)
            for k in ("x","g","M","P","Q","Pt","Qt","Ptt","Qtt"):
                self.assertFalse((direct[k]-earlier[k]).sign())
        self.assertGreaterEqual(obj["shrink"]["T_P"],21)
        self.assertGreaterEqual(obj["shrink"]["T_Q"],78)

    def test_direct_table_and_workers(self):
        status = verified(RUN/"low"/"status.json")
        self.assertEqual(status["hashes"],hashes())
        self.assertEqual(status["sha256"],digest(RUN/"low"/"grid.jsonl.gz"))
        dst = RUN/"trace"
        table = load(dst/"status.json",dst/"trace.json")
        self.assertEqual(sorted(table),[10,11])
        for m,v in table.items():
            self.assertEqual(v[0][0].lo,2**m*S)
            self.assertEqual(v[2][1].hi,m*2**(m-2)*S)

    def test_mixed_slope_and_strict_reserve(self):
        d = point(".398243")
        t = point(".129")
        c,w = LowStrip(self.family,d),LowSlope(self.family,d)
        a = w.at(t).a[1][0]
        self.assertFalse((a-quartic_box(t,d,"delta").d).sign())
        x = partials(c,w,t)
        self.assertLess(max(x[k].hi for k in ("P_d","Q_d")),0)
        self.assertFalse((transfer(t.inv())["alpha"]-response(t,d).v).sign())
        rec = verified(RUN/"low-far.json")
        self.assertGreater(min(F(z["reserve"]) for z in rec["right"]),F("2.74e-7"))

    def test_cold_and_warm_temperatures(self):
        warm = verified(RUN/"low-peaks.json")
        cells = [{k:box(v) for k,v in row.items()} for row in warm["cells"]]
        self.assertEqual(audit(cells)["lower"],warm["lower"])
        self.assertGreater(F(warm["lower"]["cooler"]),F(".00012379"))
        cold = verified(RUN/"low-cold.json")
        self.assertEqual(len(cold["cells"]),20)
        for row in cold["cells"]:
            self.assertGreater(min(map(F,row["margins"].values())),0)
        for row in cold["uniform"]["costs"]:
            self.assertLess(F(row["cost"][1]),F(row["c"]))
        data = verified(RUN/"low-shift.json")
        self.assertEqual(len(data["cells"]),50)
        for row in data["cells"]:
            self.assertFalse(issues(row))


if __name__=="__main__":
    unittest.main()
