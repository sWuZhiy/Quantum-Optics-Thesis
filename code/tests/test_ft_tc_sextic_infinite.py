"""Independent finite-chain and soluble-limit checks for infinite a6."""

from decimal import Decimal
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ft_tc_landau_paths import (confluent_simplex, landau_coefficients,
                                returning_sequences)  # noqa: E402
from ft_tc_quartic import infinite_chain  # noqa: E402
from ft_tc_sextic_infinite import (_kernel, _local_potentials, _window_gaps,
                                  finite_coefficients_from_transfer,
                                  infinite_coefficients)  # noqa: E402


def _energy(spins, J, Delta):
    n = len(spins)
    return (J * sum(spins[i] * spins[(i + 1) % n] for i in range(n))
            + Delta / 2.0 * sum(spins))


def _fixed_background_log_coefficients(T, J, Delta, spins):
    n = len(spins)
    beta = 1.0 / T
    energy0 = _energy(spins, J, Delta)
    z = {}
    for order in (2, 4, 6):
        total = 0.0
        for sequence in returning_sequences(n, order):
            current = list(spins)
            nodes = [0.0]
            for site in sequence:
                current[site] *= -1
                nodes.append(_energy(current, J, Delta) - energy0)
            assert current == list(spins)
            total += confluent_simplex(beta, tuple(nodes))
        z[order] = total / 2**order
    return (z[2], z[4] - z[2]**2 / 2.0,
            z[6] - z[2] * z[4] + z[2]**3 / 3.0)


class InfiniteSexticTests(unittest.TestCase):
    def test_exact_degeneracy_and_distinct_close_nodes(self):
        # In a uniform chain with Delta=0, flipping a connected interval
        # costs the same two broken bonds for all three lengths.
        a, b, c, ab, ac, bc, abc = _window_gaps(-.2, 0., (1,)*5)
        self.assertEqual((a, b, c, ab, bc, abc), (Decimal(".8"),)*6)
        self.assertEqual(ac, Decimal("1.6"))
        # The splitting below is physical. Never round nearby energies
        # into one cluster, even when the final float barely changes.
        split = _window_gaps(-.2, 1e-20, (1,)*5)
        self.assertEqual(split[0]-split[-1], Decimal("2e-20"))
        nodes = (Decimal(0), Decimal(0), *split[:4], split[-1])
        ref = confluent_simplex(4., nodes, precision=220)
        self.assertGreater(ref, 0.)
        self.assertAlmostEqual(_kernel(4., nodes), ref, delta=1e-14)
        # Reproduce the old binary near-tie even if passed directly.
        old_nodes = (-.8000000000000003, -.8, -.8, -.8, -.8, 0., 0.)
        self.assertAlmostEqual(_kernel(4., old_nodes),
                               confluent_simplex(4., old_nodes, precision=220), delta=1e-13)

    def test_trace_at_zero_longitudinal_field(self):
        paths = landau_coefficients(.25, -.2, 0., 6, 6)
        transfer = finite_coefficients_from_transfer(.25, -.2, 0., 6)
        for key in ("a2", "a4", "a6"):
            self.assertAlmostEqual(transfer[key], paths[key], delta=1e-11)

    def test_fixed_background_connected_decomposition(self):
        T, J, Delta = 0.257263616274686, -0.2, 0.2
        spins = (1, 1, -1, 1, -1, -1)
        local = [0.0, 0.0, 0.0]
        n = len(spins)
        for i in range(n):
            window = tuple(spins[(i + j) % n] for j in (-1, 0, 1, 2, 3))
            for k, value in enumerate(_local_potentials(1.0 / T, J, Delta, window)):
                local[k] += value
        direct = _fixed_background_log_coefficients(T, J, Delta, spins)
        for got, expected in zip(local, direct):
            self.assertLess(abs(got - expected) / (1.0 + abs(expected)), 1e-12)

    def test_finite_trace_matches_independent_paths(self):
        for T, J, Delta, N in ((0.257263616274686, -0.2, 0.2, 8),
                               (0.4, 0.2, 0.3, 6)):
            transfer = finite_coefficients_from_transfer(T, J, Delta, N)
            paths = landau_coefficients(T, J, Delta, N, 6)
            for order in (2, 4, 6):
                self.assertAlmostEqual(transfer[f"a{order}"], paths[f"a{order}"],
                                       delta=1e-11)

    def test_independent_spins_and_known_infinite_quartic(self):
        T, Delta = 0.257263616274686, 0.2
        x = Delta / (2.0 * T)
        tanh = math.tanh(x)
        sech_sq = 1.0 - tanh**2
        exact_a6 = (-tanh / (32.0 * Delta**5)
                    + sech_sq / (64.0 * T * Delta**4)
                    + sech_sq * tanh / (192.0 * T**2 * Delta**3))
        independent = infinite_coefficients(T, 0.0, Delta)
        self.assertAlmostEqual(independent["a6"], exact_a6, delta=1e-12)

        for J, D, temp in ((-0.2, 0.2, T), (0.2, 0.3, 0.4)):
            new = infinite_coefficients(temp, J, D)
            old = infinite_chain(temp, J, D)
            self.assertAlmostEqual(new["a2"], old["a2"], delta=1e-12)
            self.assertAlmostEqual(new["a4"], old["a4"], delta=1e-12)


if __name__ == "__main__":
    unittest.main()
