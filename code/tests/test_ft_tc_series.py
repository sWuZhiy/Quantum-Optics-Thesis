"""Interval tests independent of the FT-TC data."""
import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_isotherm import assess, read
from ft_tc_series import SERIES, compatibility
from ft_tc_series_jump import displacement, peak_prediction


def bands(*widths):
    return [dict(T=t, width=w) for t, w in zip((0, 3, 3.75), widths)]


class SeriesTests(unittest.TestCase):
    def test_probe_cost_reproduces_generator_rounding(self):
        # The first offset of this case differs by one rounding unit if
        # the generator's g**2 is replaced by a product in the replay.
        folder = SERIES/"scans/T253-D150"
        cfg = read(folder/"run/status.json")["config"]
        data = read(folder/"run/T0.253000.json")
        prec = read(folder/"precision.json")["cases"][0]
        row = assess(data, cfg, cfg["cases"][0], prec)
        self.assertEqual(row["probes"][0]["D"], data["probes"][0]["D"]["values"]["main"])
        data["probes"][0]["D"]["values"]["main"] = 0.
        with self.assertRaisesRegex(ValueError, "diagnostic drift"):
            assess(data, cfg, cfg["cases"][0], prec)

    def test_jump_normalization_and_peak_approximation(self):
        peak = dict(T=.5, delta=.25, curvature_half=1.)
        self.assertIsNone(peak_prediction(peak, 2, .5, .25))
        self.assertAlmostEqual(peak_prediction(peak, 4, .25, .25), 1.)
        self.assertIsNone(peak_prediction(peak, 4, .25, .75))
        best = dict(kind="interior", h=.2, value=.5)
        self.assertEqual(displacement(dict(equal=dict(best=best), onset=.5)), .1)
        with self.assertRaises(ValueError):
            displacement(dict(equal=dict(best=best), onset=.45))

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
