"""Interval tests independent of the FT-TC data."""
import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_series import compatibility


def bands(*widths):
    return [dict(T=t, width=w) for t, w in zip((0, 3, 3.75), widths)]


class SeriesTests(unittest.TestCase):
    def test_square_root(self):
        c = compatibility(bands((3.9, 4.1), (1.9, 2.1), (.9, 1.1)), 4.)
        self.assertTrue(c["square_root"]["possible"])
        self.assertFalse(c["linear"]["possible"])
        self.assertLess(c["exponents"][0], .5)
        self.assertGreater(c["exponents"][1], .5)

    def test_linear_and_contradiction(self):
        c = compatibility(bands((3.9, 4.1), (1., 1.2), (.2, .3)), 4.)
        self.assertTrue(c["linear"]["possible"])
        self.assertFalse(c["square_root"]["possible"])
        c = compatibility(bands((1., 1.2), (2., 2.2), (.1, .2)), 4.)
        self.assertIsNone(c["exponents"])

    def test_reject_no_positive_width_or_unordered(self):
        for b, tp in [(bands((0., 1.), (1., 2.)), 4.),
                      (bands((1., 2.), (1., 2.)), 3.),
                      (bands((1., 2.), (1., 2.))[::-1], 4.)]:
            with self.assertRaises(ValueError):
                compatibility(b, tp)
