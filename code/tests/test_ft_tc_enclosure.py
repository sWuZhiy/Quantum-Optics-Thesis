"""Arithmetic and independent physics checks for quartic level sets."""
from decimal import Decimal, localcontext
from fractions import Fraction
from math import factorial
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_enclosure import I, S, scaled, fmt, quartic_box, kernel_factory
from ft_tc_sign_certificate import isolate, taylor, turning_points
from ft_tc_quartic_mechanism import quartic


class EnclosureTests(unittest.TestCase):
    def contains(self, v, x):
        self.assertLessEqual(Fraction(v.lo, S), x)
        self.assertGreaterEqual(Fraction(v.hi, S), x)

    def test_signed_rounding(self):
        for a, b in ((-3, 7), (7, -3), (-11, -7), (1, 3)):
            self.contains(I(a*S)/I(b*S), Fraction(a, b))
            self.contains((I(a*S)/3)*(I(b*S)/7), Fraction(a*b, 21))
        with self.assertRaises(ZeroDivisionError):
            I(-1, 1).inv()
        with self.assertRaises(TypeError):
            scaled(.1)
        for x in [-321, 0, S-1, S, 22*S+309]:
            self.assertEqual(scaled(fmt(x)), x)

    def test_exp_and_sqrt(self):
        with localcontext() as ctx:
            ctx.prec = 100
            for s in ("32", "-32", "-.0000002", "0", ".3", "2.04", "19.11"):
                v = I(scaled(s))
                self.contains(v.exp(), Fraction(Decimal(s).exp()))
                if v.lo >= 0:
                    self.contains(v.sqrt(), Fraction(Decimal(s).sqrt()))
        with self.assertRaises(ValueError):
            I(33*S).exp()

    def test_confluent_paths_and_derivatives(self):
        # At zero energy, n+1 coincident nodes give beta^n / n!.
        # Vary a single node. Its two moments give exact derivative checks.
        z = (0, 0)
        for axis in ("delta", "beta"):
            k = kernel_factory(I(2*S), I(0), axis)
            row = k(z, (0, 1), z, z, z)
            self.contains(row.v, Fraction(16, factorial(4)))
            self.contains(row.d, Fraction(-32, factorial(5)) if axis=="delta" else Fraction(4, 3))
            self.contains(row.dd, Fraction(128, factorial(6)) if axis=="delta" else Fraction(2))

    def test_point_and_box(self):
        t = I(scaled(".257"))
        center, w = scaled(".2"), scaled(".0003")
        mid = quartic_box(t, I(center))
        box = quartic_box(t, I(center-w, center+w))
        value, derivative = taylor(mid, box, w)
        for d in [center-w, center+w, center+w//3]:
            p = quartic_box(t, I(d))
            self.assertAlmostEqual(p.v.lo/S, quartic(.257, d/S), places=10)
            for wide, small in [(value, p.v), (derivative, p.d), (box.dd, p.dd)]:
                self.assertLessEqual(wide.lo, small.lo)
                self.assertGreaterEqual(wide.hi, small.hi)

    def test_turning_points_and_isolation_veto(self):
        result = turning_points()
        for row in result.values():
            self.assertGreater(scaled(row["second"][0]), 0)
            self.assertLess(scaled(row["negative_witness"][1]), 0)
            self.assertGreater(scaled(row["upper_face_support"][0]), 0)
        with self.assertRaises(ArithmeticError):
            isolate(lambda x: 0, 0, S, 1, -1)
        with self.assertRaises(ArithmeticError):
            isolate(lambda x: 1, 0, S, 1, 1)
