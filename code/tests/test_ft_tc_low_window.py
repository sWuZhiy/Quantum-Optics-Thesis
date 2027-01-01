"""Check the two fixed-Delta windows and fail on an invalid enclosure."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))

import ft_tc_low_window as w
from ft_tc_upper_join import verified


class LowerWindowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = verified(ROOT/"results/runs/2027-01-01-ft-tc-lower/window.json")
        cls.rect,cls.summary = w.old.read_prior()

    def test_replay_cold_and_temperature(self):
        for section,settings in zip(self.data["sections"],w.SETTINGS,strict=True):
            z = w.cold(self.rect,self.summary,settings)
            z["plan"]["T"] = list(z["plan"]["T"])  # JSON stores tuples as arrays.
            self.assertEqual(z,{k:v for k,v in section.items() if k!="hot"})
            self.assertEqual([w.box(p).sign() for p in z["plan"]["m"]],[-1,1,1,-1])
            self.assertEqual([w.box(p).sign() for pair in z["F_brackets"] for p in pair],
                             [1,-1,-1,1])
            self.assertGreater(min(w.scaled(r["slack"]) for r in z["confinement"]),
                               w.scaled("6e-6"))
        wide,narrow = [w.box(s["width"]) for s in self.data["sections"]]
        self.assertGreater(wide.lo,narrow.hi)

    def test_new_hot_budget_and_cover(self):
        self.assertEqual(w.hot_bounds(),self.data["hot_bounds"])
        first,second = self.data["sections"]
        self.assertNotEqual(first["hot"]["nodes_sha256"],second["hot"]["nodes_sha256"])
        for z in (first,second):
            rows = z["hot"]["cells"]
            w.hot.audit(rows)
            with self.assertRaises(ArithmeticError):
                w.hot.audit(rows[1:])

    def test_invalid_cut_or_thermal_band(self):
        low = self.data["sections"][0]
        with self.assertRaises(ArithmeticError):
            w.confine(self.rect,w.point(".00038"),w.box(low["deficit"]))
        with self.assertRaises(ArithmeticError):
            w.thermal(w.point(".4001"),w.box([".547662",".54775"]))

    def test_orientation_reversed(self):
        low = self.data["sections"][0]
        with self.assertRaises(ArithmeticError):
            w.threshold(w.point(low["delta"]),low["T_minus"],-1)


if __name__=="__main__":
    unittest.main()
