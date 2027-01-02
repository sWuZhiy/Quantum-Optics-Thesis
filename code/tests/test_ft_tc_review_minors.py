"""Independent exact tables, directed corners and coverage tests."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys
import unittest
import zlib

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_review_minors import PACK, traces, verify_table
from ft_tc_review_corners import (
    GUARD, W, axes, cosh_power, discarded, expr, panel, prepare, weights,
)


class ReviewMinors(unittest.TestCase):
    def test_self_and_double_bond(self):
        one = traces(1, 3, 2)
        self.assertEqual(one[2,0], [2,8])
        self.assertEqual(one[0,1], [2])
        two = traces(2, 3, 1)
        self.assertEqual(two[2,0], [16,32])
        self.assertEqual(two[0,1], [8])
        with self.assertRaises(ValueError):
            traces(3, 3, 2, bits=3)

    def test_unpacked_monomial_corruption(self):
        data = [[r for r in poly if r[0]<=4 and r[1]<=1]
                for poly in json.loads(zlib.decompress(PACK.read_bytes()))[:4]]
        self.assertEqual(verify_table(data, 4, 1), [30]*3)
        # z^4 corruption is invisible at the first integer probe.
        high = next(r for r in data[1] if r[2]==4)
        high[-1] += 1
        with self.assertRaisesRegex(ValueError, "trace mismatch"):
            verify_table(data, 4, 1)

    def test_tail(self):
        self.assertEqual(cosh_power(2,2), [1,1,F(1,3)])
        a,b = expr(F(1))
        self.assertTrue(F("2.71828182845904") < a < b < F("2.71828182845905"))
        self.assertTrue(F(".001483") < F(discarded(),W) < F(".001484"))

    def test_corner_margins(self):
        data = prepare(json.loads(zlib.decompress(PACK.read_bytes())))
        coeff, tail = weights(data[0]), discarded()
        parts = json.loads(GUARD.read_bytes())["segments"]
        for i in (0,142,-1):
            r = panel(data,coeff,parts[i],tail)
            self.assertGreater(r["net"]*1000, 51*W)
            self.assertGreater(min(r["coefficients"]),0)
        with self.assertRaises(ValueError):
            axes((F(3),F(5)),(F(".1"),F(".2")))


if __name__=="__main__":
    unittest.main()
