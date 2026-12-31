import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_flank_scale import flank


class FlankScaleTests(unittest.TestCase):
    def test_stationary_limit(self):
        a2, b, v = -.26, .03, .04
        row = flank(a2, -b, v)
        x = row["h_spinodal"]**2
        r = a2+1/(16*row["g_spinodal"]**2)
        self.assertAlmostEqual(r-2*b*x+3*v*x*x, 0.)
        self.assertAlmostEqual(-2*b+6*v*x, 0.)
        self.assertAlmostEqual(r*x-b*x*x+v*x**3, row["D_sup"])
        self.assertAlmostEqual(flank(a2, -b/2, v)["D_sup"], row["D_sup"]/8)
        span = row["g6"]-row["g_spinodal"]
        prev = 0.
        for frac in (.1, .5, .99):
            test = flank(a2, -b, v, -frac*span)
            self.assertTrue(prev < test["D6"] < row["D_sup"])
            x = test["h"]**2
            r = a2+1/(16*(test["g6"]+test["offset"])**2)
            self.assertTrue(math.isclose(r, 2*b*x-3*v*x*x))
            self.assertGreater(-2*b+6*v*x, 0.)
            prev = test["D6"]

    def test_require_metastability(self):
        for args in [(-.2, .1, .03), (-.2, -.01, 0), (-.2, -.01, .03, .001),
                     (-.2, -.01, .03, -.1)]:
            with self.assertRaises(ValueError):
                flank(*args)
