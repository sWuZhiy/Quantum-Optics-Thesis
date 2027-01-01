"""Ring enclosures, signs, and the relation between free energy and R."""
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))

from ft_tc_enclosure import I, S, scaled
from ft_tc_independent_rings import reconstruction
from ft_tc_scale_coeff import DELTA, coefficients
from ft_tc_sextic_box import sextic_box


class ScaleCoefficientTests(unittest.TestCase):
    def test_outward_nodes_and_low_orders(self):
        for start in ("7.63", "8.369999"):
            lo = scaled(start)
            beta = I(lo, lo+scaled("1e-55"))
            result = coefficients(beta)
            self.assertEqual(len(result), 5)
            self.assertLess(result[0].hi-result[0].lo, scaled("1e-44"))
            self.assertLess(result[4].hi-result[4].lo, scaled("1e-26"))
            for endpoint in (beta.lo, beta.hi):
                bound = sextic_box(I(endpoint).inv(), DELTA)
                for r,key in zip(result[:3], ("a2","a4","a6"), strict=True):
                    self.assertEqual((r-bound[key]).sign(), 0)
                for outer,inner in zip(result,coefficients(I(endpoint)),strict=True):
                    self.assertTrue(outer.lo <= inner.lo <= inner.hi <= outer.hi)

    def test_shifted_ring_pairs_and_field_sign(self):
        with localcontext() as ctx:
            ctx.prec = 98
            # Diagnostic using n=k+1,k+2 at each order and different arithmetic.
            ref = reconstruction(Decimal(".125"), Decimal(".40024"), 5)
        result = coefficients(I(8*S))
        for value,q in zip(result,ref["coefficients_R"],strict=True):
            # R contains the negatives of the spin free-energy coefficients.
            self.assertTrue(value.lo <= -Fraction(q)*S <= value.hi)
        self.assertEqual([c.sign() for c in result], [-1,-1,1,1,-1])

    def test_domain(self):
        for beta in (I(scaled("7.62")), I(scaled("8.38")), I(8*S,8*S+scaled("1e-54"))):
            with self.assertRaises(ArithmeticError):
                coefficients(beta)


if __name__ == "__main__":
    unittest.main()
