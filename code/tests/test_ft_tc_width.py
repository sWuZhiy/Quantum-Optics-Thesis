"""Regression checks for the two isotherms and the single-interval hypothesis."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_isotherm import RUNS, assess, read
from ft_tc_width import compare, interval, refined_onset, select, source_encodings


def samples(t, fields, orders="cffc"):
    names = {"c": "continuous", "f": "first", "?": "unresolved"}
    return [dict(T=t, delta=d, order=names[o]) for d, o in zip(fields, orders, strict=True)]


class WidthTests(unittest.TestCase):
    def test_supplementary_source_encodings(self):
        from hashlib import sha256
        script = Path(__file__).resolve().parents[1]/"src"/"ft_tc_width_decimal.py"
        lf = script.read_bytes().replace(b"\r\n", b"\n")
        self.assertEqual(source_encodings(script), {
            sha256(lf).hexdigest(), sha256(lf.replace(b"\n", b"\r\n")).hexdigest()})

    def test_recheck_keeps_lower_values_elsewhere(self):
        eq = dict(grid=[.003, .1], values=[.4999999999, .51],
                  candidates=[dict(h=.004, value=.4999999998)])
        corrections = {.003: 5e-15, .004: 1e-14}
        self.assertEqual(refined_onset(eq, .5, corrections), .5)
        self.assertLess(refined_onset(eq, .5, {.003: -5e-15, .004: 1e-14}), .5)
        eq["values"][-1] = .48
        self.assertEqual(refined_onset(eq, .5, corrections), .48)

    def test_select_grid_and_refined_minima(self):
        cfg = dict(omega=1., h_floor=.003, diagnostic_floor_D=1e-12)
        eq = dict(grid=[.003, .01, .2], values=[.5, .500000001, .51],
                  candidates=[dict(h=.004, value=.4999999999)])
        data = dict(center=.5, g_local=.5, scans={"fine": dict(equal=eq)})
        self.assertEqual(select(data, cfg), [.003, .004, .01])
        eq["values"][-1] = .49
        with self.assertRaisesRegex(ValueError, "lower candidate"):
            select(data, cfg)

    def test_two_temperatures(self):
        cold = interval(samples(.25, [.1, .12, .20, .3]))
        warm = interval(samples(.26, [.13, .14, .16, .18]))
        self.assertEqual(cold["width"], [.08, .20])
        self.assertEqual(warm["width"], [.02, .05])
        result = compare(cold, warm)
        self.assertTrue(result["narrower"] and result["left_moves_in"] and result["right_moves_in"])
        self.assertEqual(result["sampling_margin"], .03)
        # Touching or overlapping brackets cannot establish a decrease.
        for d in (.21, .22):
            other = interval(samples(.26, [.13, .14, .16, d]))
            self.assertFalse(compare(cold, other)["narrower"])

    def test_unresolved_does_not_supply_an_endpoint(self):
        band = interval(samples(.25, [.1, .15, .2, .21, .25], "c?f?c"))
        self.assertEqual(band["left"], [.1, .2])
        self.assertEqual(band["right"], [.2, .25])
        self.assertEqual(band["width"], [0., .15])
        self.assertEqual(band["unresolved"], [.15, .21])

    def test_reject_incompatible_orders(self):
        for rows in (samples(.25, [.1, .2, .3], "?fc"), samples(.25, [.1, .2, .3], "cfc")*2,
                     samples(.25, [.1, .2, .3, .4, .5], "cfcfc"),
                     samples(.25, [.1, .2, .3], "ccc"),
                     samples(.25, [.1], "c")+samples(.26, [.2, .3], "fc")):
            with self.assertRaises(ValueError):
                interval(rows)

    def test_historical_warm_point_and_wrong_temperature(self):
        folder = RUNS/"2026-12-18-ft-tc-transfer-bracket"
        cfg = read(folder/"run/status.json")["config"]
        data = read(folder/"run/T0.257000.json")
        prec = read(folder/"precision.json")["cases"][0]
        case = cfg["cases"][0]
        r = assess(data, cfg, case, prec)
        self.assertEqual((r["T"], r["order"]), (.257, "first"))
        with self.assertRaises(ValueError):
            assess(data, cfg, dict(case, T=.255), prec)
        with self.assertRaisesRegex(ValueError, "transfer model mismatch"):
            assess(data, dict(cfg, Delta=.25), case, prec)


if __name__ == "__main__":
    unittest.main()
