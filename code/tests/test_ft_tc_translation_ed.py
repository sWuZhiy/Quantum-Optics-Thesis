"""Exact equivalence checks for translation-sector ED."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_ed import free_energy as dense_free_energy  # noqa: E402
from ft_tc_translation_ed import (  # noqa: E402
    free_energy,
    sector_dimensions,
    sector_eigenvalues,
    translation_data,
)


class TranslationSectorTests(unittest.TestCase):
    def test_sector_dimensions_span_hilbert_space(self):
        for N in range(3, 9):
            with self.subTest(N=N):
                self.assertEqual(sum(sector_dimensions(N)), 1 << N)

    def test_orbit_membership_is_complete(self):
        data = translation_data(7)
        self.assertEqual(int(data["lengths"].sum()), 1 << 7)

    def test_full_spectrum_matches_dense_hamiltonian(self):
        from ft_tc_ed import _classical_energies

        N, J, Delta, h = 6, -0.2, 0.31, 0.27
        states, diagonal = _classical_energies(J, Delta, N)
        matrix = np.diag(diagonal)
        for site in range(N):
            matrix[states, states ^ (1 << site)] = h / 2.0
        dense = np.linalg.eigvalsh(matrix)
        sectors = np.concatenate([
            sector_eigenvalues(J, Delta, h, N, momentum)
            for momentum in range(N)
        ])
        np.testing.assert_allclose(np.sort(sectors), dense, rtol=0.0, atol=2e-12)

    def test_free_energy_matches_dense_ed(self):
        for N in [5, 6, 7]:
            with self.subTest(N=N):
                parameters = (0.23, -0.2, 0.38, 0.123, N)
                expected = dense_free_energy(*parameters)
                actual, details = free_energy(*parameters, return_details=True)
                self.assertAlmostEqual(actual, expected, places=12)
                self.assertEqual(
                    details["covered_dimension_with_conjugate_multiplicity"],
                    1 << N)

    def test_sector_matrix_fortran_order_and_inplace_eigvalsh(self):
        """The in-place LAPACK path must reproduce numpy.linalg.eigvalsh."""
        from ft_tc_translation_ed import _inplace_eigvalsh, sector_matrix

        N, J, Delta, h = 6, -0.2, 0.31, 0.27
        for momentum in (0, 1):  # 0 is real, 1 is complex
            with self.subTest(momentum=momentum):
                matrix = sector_matrix(J, Delta, h, N, momentum)
                self.assertTrue(matrix.flags.f_contiguous)
                reference = np.linalg.eigvalsh(matrix.copy())
                eigenvalues = _inplace_eigvalsh(matrix)
                np.testing.assert_allclose(
                    eigenvalues, reference, rtol=0.0, atol=1e-10)


if __name__ == "__main__":
    unittest.main()
