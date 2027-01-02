"""Independent spin-basis perturbation checks for the T=0 series."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/src"))

from ft_tc_excess_zero import (K, coefficients, continuous, majorant, pointwise,
                               pt, span, tail, unique)
from ft_tc_enclosure import S

RESULT = ROOT / "results/runs/2027-01-02-ft-tc-excess/zero/zero.json"


def exact_coefficients(n, d, top):
    """Full periodic spin strings, ordinary nondegenerate perturbation theory."""
    basis = range(1 << n)
    poles = [s.bit_count()*d+F(2, 5)*(s ^ (s >> 1 | (s % 2) << (n-1))).bit_count()
             for s in basis]
    vectors = [[F(s == 0) for s in basis]]
    energy = [F(0)]
    for k in range(1, top+1):
        move = [sum(vectors[-1][s ^ (1 << i)] for i in range(n)) for s in basis]
        energy.append(-move[0])
        if k < top:
            vectors.append([F(0)]+[
                (move[s]+sum(energy[j]*vectors[k-j][s] for j in range(2, k, 2)))/poles[s]
                for s in range(1, 1 << n)])
    return [-energy[k]/(n*(1 << k)) for k in range(2, top+1, 2)]


class ExcessZero(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(RESULT.read_bytes())

    def test_full_spin_perturbation(self):
        d = F(".397993")
        pressure = exact_coefficients(10, d, 10)
        for c, expected in zip(coefficients(pt(d), 9), pressure, strict=True):
            self.assertLessEqual(c.lo, S*expected)
            self.assertGreaterEqual(c.hi, S*expected)
        self.assertEqual(pressure[0], 1/(4*(d+F(".8"))))

    def test_tail(self):
        self.assertEqual(self.data["majorant"], majorant()[1])
        self.assertGreater(F(self.data["majorant"]["slack"][0]), 0)
        self.assertLess(tail(pt(".007").hi, 1).hi, pt("6e-15").lo)
        with self.assertRaises(ArithmeticError):
            tail(pt(".058").hi, 0)

    def test_focus(self):
        row, = [r for r in self.data["rows"] if r["delta"][0] == "0.397993"]
        self.assertEqual(row, pointwise(".397993"))
        self.assertLess(F(row["P0"][1])-F(row["P0"][0]), F("8e-15"))
        self.assertEqual(continuous(".39799", ".398", ".007"), self.data["focus"])

    def test_strip(self):
        strips = self.data["strips"]
        self.assertEqual(strips[0]["delta"][0], "0.39")
        self.assertEqual(strips[-1]["delta"][1], "0.398")
        for l, r in zip(strips, strips[1:]):
            self.assertEqual(l["delta"][1], r["delta"][0])
        for section in strips+[self.data["focus"], self.data["band"]]:
            self.assertLess(F(section["curvature"][1]), 0)
            self.assertLess(F(section["dP0"][1]), 0)
        self.assertEqual(self.data["order"], K)
        for row in self.data["rows"]:
            c = [span(*v) for v in row["coefficients"]]
            bound = ".007" if F(row["delta"][0]) >= F(".3975") else ".03"
            x, _ = unique(c, F(bound))
            self.assertEqual(x.pair(), row["x"])
            check = row["check"]
            self.assertLess(F(check["ring"][0]), F(check["pressure"][0]))
            self.assertLess(F(check["pressure"][1]), F(check["ring"][1]))
