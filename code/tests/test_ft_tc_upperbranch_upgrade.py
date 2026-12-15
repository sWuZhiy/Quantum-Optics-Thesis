"""Non-diagonalization tests for the upper-branch upgrade driver."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_upperbranch_upgrade import (  # noqa: E402
    n14_summary,
    slice_from_payload,
    stable_delta_label,
)


class UpperBranchUpgradeTests(unittest.TestCase):
    def test_extracts_two_temperature_slice(self):
        payload = {"parameters": {
            "T": [0.2, 0.22], "J": -0.2, "Delta": 0.38, "omega": 1.0}}
        case = slice_from_payload(payload, Path("input.json"))
        self.assertEqual(case["T"], [0.2, 0.22])
        self.assertEqual(case["Delta"], 0.38)

    def test_rejects_unordered_temperatures(self):
        payload = {"parameters": {
            "T": [0.22, 0.2], "J": -0.2, "Delta": 0.38, "omega": 1.0}}
        with self.assertRaises(ValueError):
            slice_from_payload(payload, Path("input.json"))

    def test_stable_delta_label(self):
        self.assertEqual(stable_delta_label(0.3), "0p3")

    def test_n14_comparison_summary(self):
        minimum = {
            "g_equal": 0.49,
            "nlce": {"g_equal_aitken": 0.489},
            "transfer": {"extrap_last3": 0.491},
        }
        summary = n14_summary(0.5, minimum, 0.492)
        self.assertAlmostEqual(summary["depth_below_g_local"], 0.008)
        self.assertAlmostEqual(summary["N14_minus_N12"], 0.002)
        self.assertAlmostEqual(summary["signal_to_N14_N12_change"], 4.0)


if __name__ == "__main__":
    unittest.main()
