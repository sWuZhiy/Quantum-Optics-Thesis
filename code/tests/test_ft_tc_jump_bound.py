from decimal import Decimal
from fractions import Fraction
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_jump_bound import witness


class JumpTests(unittest.TestCase):
    def test_witness_and_improvement(self):
        for t,d in [(".2572",".213"), (".12559936",".40024")]:
            row = witness(t,d)
            basic = witness(t,d,"full")
            for field in ("radius", "jump_lower", "depth_lower"):
                self.assertGreater(Decimal(row[field]),Decimal(basic[field]))
            self.assertGreater(Decimal(row["isolation_margin"]),0)
            r, x, y, c, gain = (Fraction(row[k]) for k in
                ("radius","trial_squared","excluded_squared","free_energy_bound","gain_lower"))
            a = row["coefficients"]
            b0, b1 = [-Fraction(z) for z in reversed(a["a4"])]
            v0, v1 = map(Fraction, a["a6"])
            def tail(z):
                return c*z**3/(r**8*(1-z/r**2))
            self.assertTrue(0 < y < x < r*r)
            self.assertGreaterEqual(b0*x-v1*x*x-tail(x),gain)
            self.assertGreater(b0, 2*v1*y)
            self.assertLess(b1*y-v0*y*y+tail(y),gain)
            self.assertLessEqual(Fraction(row["jump_lower"])**2,y*(-Fraction(a["a2"][1])+gain))
            self.assertGreater(gain, 0)

    def test_cannot_certify_positive_quartic(self):
        with self.assertRaises(ArithmeticError):
            witness(".2575",".213")
