"""The closed cold strip, fold, and first nonzero penalty difference."""
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_bridge_thermal import response
from ft_tc_crossing_strip_fold_grid import hashes, digest
from ft_tc_crossing_strip_fold_local import FoldSlope, FoldStrip, Family
from ft_tc_crossing_strip_fold_peaks import audit
from ft_tc_crossing_strip_fold_signed import Signed
from ft_tc_crossing_strip_fold_limit import coefficients
from ft_tc_crossing_strip_frost_energy import cubic, inverse
from ft_tc_crossing_strip_frost_cold import final_cold, latent, coefficients as cold_coefficients
from ft_tc_crossing_strip_frost_quartic import band, T0
from ft_tc_enclosure import quartic_box, I, ONE, S
from ft_tc_scale_field import point, box, power
from ft_tc_upper_join import verified

RUN = ROOT/"results"/"runs"/"2027-01-02-ft-tc-crossing"/"strip"


class ClosingJumps(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.family = Family(RUN)
        cls.path = RUN/"fold"

    def test_cold_rates_and_merged_poles(self):
        for label in (".4",".400000001",".40015",".40026"):
            d = point(label)
            c = band(d,True)
            b = T0.inv()
            f = c["F0"]+c["z4"]*c["scaled"]*b
            df = c["F_beta"]*c["z4"]*b
            a = 1/(4*(d+point(".8")))+c["z4"]*c["S"]
            before = quartic_box(T0,d,"beta")
            self.assertEqual((f-before.v).sign(),0)
            self.assertEqual((df-before.d).sign(),0)
            self.assertEqual((a-response(T0,d).v).sign(),0)
        self.assertRaises(ArithmeticError,band,point(".39999"))

    def test_cubic_price_and_uniform_tail(self):
        poly = [13,-6,3,-10,15]
        samples = [sum(a*j**i for i,a in enumerate(poly)) for j in range(len(poly)+1)]
        self.assertEqual(inverse(samples),poly)
        self.assertRaises(ArithmeticError,inverse,samples[:-1]+[0])
        data = verified(self.path/"cold.json")
        self.assertEqual(data["boundary"]["cubic"],cubic())
        self.assertEqual(data["halfline"],final_cold())
        self.assertEqual(data["entropy"],latent(band()))
        self.assertEqual(data["middle"],cold_coefficients(verified(self.path/"frost-grid.json")))
        self.assertGreater(min(F(data[k]["minus_Rxx"]) for k in ("middle","halfline")),F(".0137"))

    def test_signed_and_physical_stationary_point(self):
        t,d = point(".127"),point(".40017")
        c = FoldStrip(self.family,d)
        pos = c.arc(t)
        ext = Signed(c).arc(t)
        self.assertGreater(ext["x"].lo,0)
        for key,v in pos.items():
            self.assertFalse((v-ext[key]).sign())
        self.assertLess(Signed(FoldStrip(self.family,point(".40026"))).arc(t)["x"].hi,0)
        z = FoldSlope(self.family,d).at(t)
        self.assertFalse((z.a[1][0]-quartic_box(t,d,"delta").d).sign())

    def test_full_cover_and_tip(self):
        status = verified(self.path/"status.json")
        self.assertEqual(status["hashes"],hashes())
        self.assertEqual(status["sha256"],digest(self.path/"grid.jsonl.gz"))
        data = verified(self.path/"peaks.json")
        rows = [{k:box(v) for k,v in y.items()} for y in data["cells"]]
        self.assertEqual(audit(rows),data["report"])
        self.assertRaises(ArithmeticError,audit,rows[1:])
        tip = data["tip"]
        self.assertEqual([box(v["F"]).sign() for v in tip["ends"]],[-1,1])
        for k,v in tip["bounds"].items():
            a,b = box(v),box(tip["legacy"][k])
            self.assertTrue(a.lo<b.lo<=b.hi<a.hi)

    def test_relative_losses_and_geometry(self):
        data = verified(self.path/"limit.json")
        z,_ = coefficients(self.family,data["tip"])
        for k,v in z.items():
            self.assertEqual(v.pair(),data["coefficients"][k])
        self.assertFalse((z["contrast"]-power(z["shift_T"]/z["T_half"],2)).sign())
        rec = verified(self.path/"geometry.json")
        switch = rec["switch"]
        self.assertEqual([box(switch[k]).sign() for k in ("Z_left","Z_right","Z_d")],[1,-1,-1])
        self.assertEqual(len(rec["tail"]),7)
        loss = verified(self.path/"loss.json")
        for row in loss["cells"]:
            self.assertGreater(box(row["penalties"]["C_Q_minus_C_P_per_gap2"]).lo,473*S)


if __name__=="__main__":
    unittest.main()
