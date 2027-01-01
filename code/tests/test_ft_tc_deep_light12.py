"""Standing-wave decomposition independently checked against the small-ring code."""
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"code/src"))
import ft_tc_deep_light as sweep
import ft_tc_deep_light12 as large


class StandingWaveTests(unittest.TestCase):
    def test_all_momenta(self):
        original = sweep.sectors
        for n in range(3, 11):
            a = large.extended_spectrum(n, .4001, .55, 4)
            self.assertIs(sweep.sectors, original)
            b = sweep.spectrum(n, .4001, .55, 4)
            def energies(s):
                return np.sort(np.repeat(s.e, s.multiplicity))
            np.testing.assert_allclose(energies(a), energies(b), rtol=0, atol=2e-12)
            for t in (.128, .89):
                np.testing.assert_allclose(a.trace(a.probabilities(t)),
                                           b.trace(b.probabilities(t)), rtol=0, atol=2e-12)

    def test_12_spin_operators(self):
        # Check traces of the three full spin operators and their products
        # without constructing a 2**12 times 2**12 dense matrix.
        n = 12
        totals = np.zeros(6)
        for m, spin, x in large.standing_sectors(n):
            for b, z in spin:
                self.assertEqual(b.shape, z.shape)
                totals += m*np.array([np.trace(b), np.trace(z), np.sum(b*z),
                                      np.sum(b*b), np.sum(z*z), 0])
            totals[-1] += m*2*np.sum(x*x)
        target = n*(1 << n)
        np.testing.assert_allclose(totals, [0, 0, 0, target, target, target], atol=1e-10, rtol=1e-13)
        plan = large.plan()
        self.assertEqual(plan["largest_block"], 5190)
        self.assertEqual(np.dot(plan["spin_sector_widths"], plan["multiplicity"]), 1 << n)

    def test_invalid_setup_restores_provider(self):
        original = sweep.sectors
        with self.assertRaises(ValueError):
            large.extended_spectrum(12, .4, .55, 5)
        self.assertIs(sweep.sectors, original)


if __name__ == "__main__":
    unittest.main()
