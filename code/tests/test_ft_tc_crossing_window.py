"""Consistency checks for the temperature cover and two projection bounds."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_crossing_window import (
    I, box, estimate, monotonicity, positive, pt, rectangles,
)
from ft_tc_crossing_snapshots import STATIONS


class CrossingWindowTests(unittest.TestCase):
    def test_closed_cover_and_snapshots(self):
        cells = rectangles(".16", ".2138", 538) + rectangles(".2138", ".214", 20)
        self.assertEqual(cells[0].lo, pt(".16").lo)
        self.assertEqual(cells[-1].hi, pt(".214").hi)
        self.assertTrue(all(a.hi == b.lo for a, b in zip(cells, cells[1:])))
        self.assertTrue(all(t.hi > t.lo for t in cells))
        stations = {(n, t) for n, t, _, _ in STATIONS}
        self.assertEqual(len(stations), len(STATIONS))
        self.assertTrue({(750, t) for t in (".175", ".19", ".20")} <= stations)

    def test_cold_majorant(self):
        left = pt(".16")
        bound = positive(I(left.lo, pt(".16001").hi))
        refined = estimate(left)
        self.assertGreater(bound.lo, 0)
        self.assertLess(bound.lo, box(refined["projection_dynamic"]).lo)
        self.assertLess(box(refined["physical_NU"]).hi, 0)

    def test_warm_slopes(self):
        result = monotonicity(I(pt(".2138").lo, pt(".21381").hi))
        for key in ("static_slope", "dynamic_slope"):
            self.assertLess(box(result[key]).hi, 0)


if __name__ == "__main__":
    unittest.main()
