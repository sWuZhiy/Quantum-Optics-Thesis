"""Small-volume reference tests and fail-closed checks for the global certificates."""
from decimal import Decimal, localcontext
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_global import I, ONE, ZERO, S, P, scaled, certify, exponential
from ft_tc_open_trace import short_trace
from ft_tc_rectangle import budgets, contiguous, derivative, roots, transform, fields
from ft_tc_fold_correction import Expansion, integral_factory, inverse_coefficients, quartic
from ft_tc_enclosure import quartic_box


class GlobalTests(unittest.TestCase):
    def test_repeated_simplex_and_two_parameter_expansion(self):
        # Three identical nodes have integral beta^2 exp(-beta Delta)/2.
        u = Expansion({(1,0):ONE})
        s = Expansion({(0,1):ONE})
        b, d = (I(scaled(".25"))+u).inv(), I(scaled(".3"))-s
        result = integral_factory(b,d)(*((0,1),)*3)
        reference = b*b*(-b*d).exp()/2
        for key in reference.c:
            diff = result[key]-reference[key]
            self.assertFalse(diff.sign())
            self.assertLess(diff.mag(),10**21)
        t0,d0 = I(scaled(".257")), I(scaled(".21"))
        f = quartic(t0,d0,True)
        other = quartic_box(t0,d0)
        for x,y in [(f[0,0],other.v),(f[1,0],other.d),(2*f[2,0],other.dd)]:
            self.assertFalse((x-y).sign())
            self.assertLess((x-y).mag(),10**25)

    def test_exactly_solvable_fold(self):
        u = Expansion({(1,0):ONE})
        s = Expansion({(0,1):ONE})
        # (u-3s)^2 = 4s(1-5s)^2, with a harmless analytic positive multiplier.
        f = ((u-3*s)*(u-3*s)-4*s*(1-5*s)*(1-5*s))*(u+s).exp()
        c,m,k = inverse_coefficients(f)
        for interval,truth in [(c,4),(m,3),(k,-5)]:
            self.assertFalse((interval-truth).sign())
            self.assertLess((interval-truth).mag(),10000)

    def test_open_and_periodic_against_dense_matrices(self):
        t, d = I(scaled(".125")), I(scaled(".4"))
        for n, ends in [(1, (-1, 1)), (2, (1, 1)), (2, None), (3, None)]:
            series = P(short_trace(t, d, n, ends, 40))
            # Independently construct the Hamiltonian with tensor products.
            def op(m, i):
                v = np.array([[1.]])
                for k in range(n):
                    v = np.kron(v, m if k == i else np.eye(2))
                return v
            z = [op(np.diag([-1., 1.]), i) for i in range(n)]
            x = sum(op([[0., 1.], [1., 0.]], i) for i in range(n))
            h0 = .2 * sum(z) - .2 * sum(a @ b for a, b in zip(z, z[1:]))
            if ends:
                h0 += .1 * sum(ends) * np.eye(2**n) - .2 * (ends[0]*z[0] + ends[1]*z[-1])
            else:
                h0 -= .2 * z[-1] @ z[0]
            for h in (0., .25, .5):
                actual = np.exp(-8 * np.linalg.eigvalsh(h0 + .5*h*x)).sum()
                calc = series.interval(I(scaled(str(h*h))))
                self.assertLess(abs(calc.lo/S/actual - 1), 2e-12)
                self.assertLess(abs(calc.hi/S/actual - 1), 2e-12)

    def test_inclusion_and_degree_reduction(self):
        f = exponential(ONE, 24)
        g = (f - 3) * (f + 1)
        with localcontext() as ctx:
            ctx.prec = 85
            for x in ("0", ".25", "1.45", "2"):
                y = Decimal(x).exp()
                expected = (y - 3)*(y + 1)*S
                box = g.interval(I(scaled(x)))
                self.assertLessEqual(box.lo, expected)
                self.assertGreaterEqual(box.hi, expected)
        with self.assertRaises(ArithmeticError):
            g.exact_zeros(1)

    def test_field_and_sign_guards(self):
        row = certify(I(scaled(".2575")), I(scaled(".213")))
        self.assertEqual(scaled(row["tiles"][0]["x"][0]), 0)
        self.assertEqual(row["tiles"][-1]["x"][1], row["x_end"])
        with self.assertRaises(ArithmeticError):
            certify(I(scaled(".12559936")), I(scaled(".40024")))
        with self.assertRaises(ArithmeticError):
            certify(ONE, ONE, "outside")
        with self.assertRaises(ArithmeticError):
            contiguous([{"x": ["0", ".2"]}, {"x": [".21", "1"]}], "x", 0, S)
        self.assertIsNone(fields({k:P([ZERO, ZERO]) for k in ("ring","W","shift","trace","det")}))

    def test_chebyshev(self):
        budgets()
        # T3 + 2*T1 and its derivative 6*T2 + 5*T0.
        v = [row[0] for row in transform([[4*t*t*t-t] for t in roots(8)])]
        for series, truth in [(v, [0,2,0,1,0,0,0,0]), (derivative(v), [5,0,6,0,0,0,0,0])]:
            for value, expected in zip(series, truth, strict=True):
                self.assertLessEqual(value.lo, expected*S)
                self.assertGreaterEqual(value.hi, expected*S)
                self.assertLess(value.hi-value.lo, 10**10)
