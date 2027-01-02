"""Arithmetic, coverage and normalization of the odd-minor tail revision."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
import ft_tc_review_tail as report


class TailTests(unittest.TestCase):
    def test_series(self):
        self.assertEqual(report.cosh_coefficient(1, 0), 1)
        self.assertEqual(report.cosh_coefficient(3, 2), F(7, 8))
        self.assertEqual(report.tail(0, 2), 0)
        self.assertGreater(report.exp_up(1), F("2.718281828459045"))
        self.assertLess(report.exp_up(1), F("2.718281828459046"))
        with self.assertRaises(ArithmeticError):
            report.tail(F(6), 5)

    def test_gram_rank_and_parity(self):
        self.assertEqual(report.gram(1, F(4)), 1)
        self.assertEqual(report.gram(5, F(0)), 0)
        self.assertLess(report.gram(3, F(4)), F(".828181"))
        self.assertLess(report.gram(5, F(4)), F(".525764"))
        with self.assertRaises(ArithmeticError):
            report.gram(4, F(4))

    def test_rejects_missing_first_panel(self):
        sign = report.load(report.OLD/"locus/sign.json")
        guard = report.load(report.OLD/"locus/guard.json")
        fold = report.load(report.FOLD)
        report.check_cover(sign, guard, fold)
        guard["segments"][0]["z"][0] = ".056024"
        with self.assertRaises(ArithmeticError):
            report.check_cover(sign, guard, fold)

    def test_precision_and_rounding(self):
        self.assertLessEqual(report.floor5(F(1, 3)), F(1, 3))
        self.assertGreaterEqual(report.ceil5(F(1, 3)), F(1, 3))
        self.assertEqual(report.directed(F(1, 3), 3, upper=True), "0.334")
        self.assertEqual(report.directed(F(1, 3), 3, upper=False), "0.333")
        with self.assertRaises(ArithmeticError):
            report.precision(F(0))

    def test_archived_rows(self):
        archived = report.ROOT/"results/runs/2027-01-02-ft-tc-review/tail/summary.json"
        saved = json.loads(archived.read_bytes())
        fresh = report.review()
        for key in ("rows", "precision", "minimum_cubic_lower", "max_tail_upper",
                    "energy_factor_lower"):
            self.assertEqual(fresh[key], saved[key])


if __name__ == "__main__":
    unittest.main()
