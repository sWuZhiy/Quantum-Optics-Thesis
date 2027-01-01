"""Checks for the shrinking coexistence line, including its coupling integral."""
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/src"))
from ft_tc_enclosure import I, scaled
from ft_tc_scale_merger import Arc, bracket, measure, box, point, midpoint_box
from ft_tc_scale_series import inside
from ft_tc_upper_join import verified


class MergerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        base = ROOT / "results/runs/2027-01-01-ft-tc-scaling"
        cls.data = verified(base / "merger.json")
        cls.fold = json.loads((base / "fold.json").read_bytes())

    def test_odd_panel_length(self):
        self.assertEqual(midpoint_box(I(0, 3)).pair(), I(1, 2).pair())
        self.assertEqual(midpoint_box(I(2, 6)).pair(), I(4).pair())

    def test_tails_do_not_require_unique_maximum(self):
        # Two maxima at 1 and 3, with an intervening minimum at 2.
        def evaluate(t):
            return {"phi": -(t-1)*(t-2)*(t-3), "g": 4-t}
        t, g = bracket(evaluate, box(["0", "4"]), "phi", scaled("1e-5"))
        self.assertTrue(inside(box(["1", "3"]), t))
        self.assertLess(t.hi-t.lo, scaled("2.0001"))
        self.assertEqual(g.pair(), (4-t).pair())
        with self.assertRaises(ArithmeticError):
            bracket(evaluate, box(["0", ".5"]), "phi", scaled("1e-5"))

    def test_area_and_peak_limits(self):
        rows = self.data["rows"]
        self.assertEqual(len(rows), 5)
        for key in ("peak_ratio", "area_ratio"):
            errors = [(box(r[key])-1).mag() for r in rows]
            self.assertTrue(all(a > b for a, b in zip(errors, errors[1:])))
            self.assertLess(errors[-1], scaled("2e-8"))
        for row in rows:
            self.assertGreater(box(row["g_phi"]).lo, box(row["g_Q"]).hi)
            self.assertGreater(box(row["area"]).lo, box(row["slivers"]).hi)

    def test_replay_interior_section(self):
        row = self.fold["sections"][2]
        arc = Arc(point(row["delta"]), point(row["cut"]))
        actual = measure(arc, box(row["Tminus"]), box(row["Tplus"]), box(row["epsilon"]))
        for name, val in actual.items():
            self.assertEqual(val.pair(), self.data["rows"][2][name])
        with self.assertRaises(ArithmeticError):
            Arc(point(".399"), I(scaled("1e-10")))


if __name__ == "__main__":
    unittest.main()
