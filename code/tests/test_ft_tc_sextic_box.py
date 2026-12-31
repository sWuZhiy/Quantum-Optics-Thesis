"""Zero-field sextic enclosures, path combinatorics and Markov perturbation."""
from itertools import product
from math import comb, tanh
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_enclosure import I, S, quartic_box, scaled
from ft_tc_sextic_box import K22, K42, K222, _gap, _history, _resolvent, sextic_box
from ft_tc_sextic_infinite import infinite_coefficients
from ft_tc_sign_certificate import turning_points


class SexticBoxTests(unittest.TestCase):
    def test_paths_and_all_intermediate_energies(self):
        self.assertEqual([(len(c), sum(count for _, count in c)) for c in (K22, K42, K222)],
                         [(4, 6), (7, 15), (43, 90)])

        def twice_energy(spins, d):
            bonds = sum(a*b for a, b in zip(spins, spins[1:]))
            return 2*scaled("-.2")*bonds + d*sum(spins)

        for window in product((-1, 1), repeat=5):
            for mask in range(8):
                flipped = list(window)
                for i in range(3):
                    if mask & (1 << i):
                        flipped[i+1] *= -1
                c, slope = _gap(window, mask)
                for d in (0, scaled(".213")):
                    self.assertEqual(2*(c+slope*d),
                                     twice_energy(flipped, d)-twice_energy(window, d))

    def test_exact_history_resolvent(self):
        # Transition flips the last bit with probability 1/4. On the
        # centred first-spin observable, P^3 gives the last spin exactly.
        p = [(I(3*S//4), I(S//4)), (I(S//4), I(3*S//4))]*8
        histories = [tuple(2*b-1 for b in _history(i)) for i in range(16)]
        rhs = [I(S*h[0]) for h in histories]
        result = _resolvent(p, I(S//2), rhs)
        for value, (l, s, t, r) in zip(result, histories):
            expected = S*(l+s+t+2*r)
            self.assertEqual((value.lo, value.hi), (expected, expected))

    def test_turning_boxes(self):
        for name, box in turning_points().items():
            t = I(*map(scaled, box["T"]))
            d = I(*map(scaled, box["delta"]))
            coeff = sextic_box(t, d)
            self.assertLess(coeff["a2"].hi, 0)
            self.assertEqual(coeff["a4"].sign(), 0)
            self.assertGreater(coeff["a6"].lo, scaled(".03" if name == "peak" else ".008"))
            self.assertLess(coeff["a6"].hi, scaled(".04" if name == "peak" else ".01"))
            for x, y in product((t.lo, t.hi), (d.lo, d.hi)):
                corner = sextic_box(I(x), I(y))
                for key, value in corner.items():
                    self.assertLessEqual(coeff[key].lo, value.lo)
                    self.assertGreaterEqual(coeff[key].hi, value.hi)

    def test_against_quartic_and_floating_point_transfer(self):
        for t, d, expected in [(".2572", ".213", 1), (".25", ".2", 1), (".5", ".25", -1)]:
            T, delta = I(scaled(t)), I(scaled(d))
            coeff = sextic_box(T, delta)
            self.assertEqual(coeff["a6"].sign(), expected)
            reference = quartic_box(T, delta).v
            self.assertLessEqual(max(reference.lo, coeff["a4"].lo),
                                 min(reference.hi, coeff["a4"].hi))
            numerical = infinite_coefficients(float(t), -.2, float(d))
            for key, value in coeff.items():
                self.assertAlmostEqual((value.lo+value.hi)/(2*S), numerical[key], delta=1e-10)

    def test_zero_longitudinal_field_against_free_fermions(self):
        # For Delta=0 the free energy averages -T log(2 cosh(beta sqrt(y)))
        # over k, where y = J^2 + |J| h cos(k) + h^2/4. Obtain the Taylor
        # coefficients at J^2 from 4y u'' + 2u' = beta^2 u for u=cosh(beta sqrt(y)).
        j, temp = .2, .25
        beta = 1/temp
        u = [1, beta*tanh(beta*j)/(2*j)]  # normalized by u(J^2)
        for n in range(5):
            u.append((beta**2*u[n] - (4*n+2)*(n+1)*u[n+1])/(4*j*j*(n+1)*(n+2)))
        log_u = [0]
        for n in range(1, 7):
            log_u.append(u[n]-sum(k*log_u[k]*u[n-k] for k in range(1, n))/n)
        coeff = sextic_box(I(S//4), I(0))
        numerical = infinite_coefficients(temp, -j, 0.)
        for m in (2, 4, 6):
            # Use average(cos(k)^(2r)) = binomial(2r,r)/4^r.
            expected = -temp*sum(log_u[n]*comb(n, m-n)*j**(2*n-m)*comb(2*n-m, n-m//2)
                                 for n in range(m//2, m+1))/2**m
            result = coeff[f"a{m}"]
            self.assertAlmostEqual((result.lo+result.hi)/(2*S), expected, delta=1e-12)
            self.assertAlmostEqual(numerical[f"a{m}"], expected, delta=1e-12)

    def test_positive_temperature(self):
        with self.assertRaises(ValueError):
            sextic_box(I(0, S), I(0))


if __name__ == "__main__":
    unittest.main()
