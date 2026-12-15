"""Planning tests for the controlled N=20 memory probe."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_n20_memory_probe import theoretical_plan  # noqa: E402


class N20MemoryProbeTests(unittest.TestCase):
    def test_real_sector_matrix_size(self):
        plan = theoretical_plan(20, 0, 52488, False)
        self.assertEqual(plan["hilbert_dimension"], 1 << 20)
        self.assertAlmostEqual(plan["matrix_gib"], 20.526276111602783)

    def test_complex_sector_is_twice_real_storage(self):
        real = theoretical_plan(20, 0, 52488, False)
        complex_plan = theoretical_plan(20, 1, 52488, True)
        self.assertEqual(complex_plan["matrix_bytes"], 2 * real["matrix_bytes"])


if __name__ == "__main__":
    unittest.main()
