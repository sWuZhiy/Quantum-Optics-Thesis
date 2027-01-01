"""Unit tests for the independent periodic projection audit."""
from decimal import Decimal as D, localcontext
from math import comb, factorial
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
import ft_tc_projection_audit as rings


class ProjectionTests(unittest.TestCase):
    def test_inverse_laplace_confluent_poles(self):
        with localcontext() as ctx:
            ctx.prec = 70
            beta = D(".73")
            weights = {D(0):D(1),D(2):(-2*beta).exp()}
            self.assertEqual(rings.residue(beta,[D(0)]*3,weights),beta*beta/2)
            expected = beta/2-(1-weights[D(2)])/4
            got = rings.residue(beta,[D(0),D(2),D(0)],weights)
            self.assertLess(abs(got-expected),D("1e-67"))

    def test_cyclic_factor_for_free_spins(self):
        # With no static energy the trace is (2*cosh(beta*h/2))^N.
        with localcontext() as ctx, patch.object(rings,"J",D(0)):
            ctx.prec = 60
            beta = D("1.17")
            for n in (3, 4):
                for k in (1, 2, 3):
                    expected = sum(comb(n,m)*(beta*(n-2*m)/2)**(2*k) for m in range(n+1))
                    expected /= factorial(2*k)
                    value = rings.trace_coefficient(n,k,beta,D(0))
                    self.assertLess(abs(expected-value),D("1e-55"))

    def test_sextic_at_zero_longitudinal_field(self):
        # Three cyclic moments begin to need N=4 for uncontaminated h^6.
        with localcontext() as ctx:
            ctx.prec = 64
            t = D(".3")
            with self.assertRaises(ArithmeticError):
                rings.response(t,D(0),3,3)
            x = rings.response(t,D(0),4,3)
            y = rings.response(t,D(0),5,3)
            for k,v in x.items():
                self.assertLess(abs(v-y[k]),D("1e-54"))

    def test_main_section(self):
        with localcontext() as ctx:
            ctx.prec = 70
            def f(t):
                return rings.response(t,D(".2"))["a4"]
            x = rings.zero(f,D(".247"),D(".2575"))
            self.assertLess(abs(x-D(".25726361627468")),D("1e-14"))
            self.assertGreater(rings.response(x,D(".2"),4,3)["a6"],0)
            with self.assertRaises(ArithmeticError):
                rings.zero(f,D(".25"),D(".251"))
