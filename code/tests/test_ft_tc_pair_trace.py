from decimal import Decimal, localcontext
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_enclosure import I, S, scaled, ZERO
from ft_tc_pair_trace import trace, exclusion
from ft_tc_small_field import exclusion as basic
from ft_tc_pair_jump import improve
from ft_tc_jump_bound import witness


class SmallFieldTests(unittest.TestCase):
    def test_negative_quartic_strengthening(self):
        row = witness(".12559936",".40024")
        new = improve(row)
        for k in ("jump_lower","depth_lower","gain_lower"):
            self.assertGreater(Decimal(new[k]),Decimal(row[k]))
        self.assertGreater(Decimal(new["gain_lower"]),Decimal(new["excluded_gain_upper"]))
        self.assertGreater(Decimal(new["trial_squared"]),Decimal(new["excluded_squared"]))

    def test_periodic_two_site_trace(self):
        # At Delta=0 the four energies are +/-sqrt( (2J)^2 + (h1 +/- h2)^2/4 ).
        with localcontext() as ctx:
            ctx.prec = 90
            for a,b in [("0","0"),(".3","0"),(".29",".29"),(".2","-.31")]:
                value = trace(I(4*S), ZERO, I(scaled(a)), I(scaled(b)))
                exact = Decimal(0)
                for sign in (-1,1):
                    z = 4*(Decimal(".16")+((Decimal(a)+sign*Decimal(b))/2)**2).sqrt()
                    exact += z.exp()+(-z).exp()
                self.assertLessEqual(Decimal(value.lo)/S,exact)
                self.assertGreaterEqual(Decimal(value.hi)/S,exact)

    def test_ordinary_continuous_candidate(self):
        row = basic([".2575"]*2,[".213"]*2)
        newer = exclusion(row)
        self.assertGreater(Decimal(newer["h"]), Decimal(row["h"]))
        self.assertGreater(Decimal(newer["margin"]),0)
        self.assertGreater(Decimal(newer["residual_lower"]),0)
        with self.assertRaises(ArithmeticError):
            basic([".2572"]*2,[".213"]*2)
        with self.assertRaises(ArithmeticError):
            basic([".2575"]*2,[".213"]*2,True)
