"""Fast payload tests for the N=16 upper-branch driver."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_upperbranch_n16 import comparison, output_name, select_case  # noqa: E402


class UpperBranchN16Tests(unittest.TestCase):
    def setUp(self):
        self.payload = {
            "status": "complete",
            "parameters": {"J": -0.2, "Delta": 0.38, "omega": 1.0},
            "N14_targeted_check": {
                "T": 0.19, "h": 0.12,
                "comparison": {"g_equal": 0.499},
            },
            "values": [{
                "g_local": 0.5,
                "minima": [{
                    "g_equal": 0.498,
                    "nlce": {"g_equal_aitken": 0.4991},
                    "transfer": {"extrap_last3": 0.4989},
                }],
            }],
        }

    def test_select_case(self):
        case = select_case(self.payload, Path("input.json"))
        self.assertEqual(case["Delta"], 0.38)
        self.assertEqual(case["g_previous"], 0.499)

    def test_comparison(self):
        case = select_case(self.payload, Path("input.json"))
        result = comparison(case, 0.4995, 16)
        self.assertAlmostEqual(result["depth_below_g_local"], 0.0005)
        self.assertAlmostEqual(result["N16_minus_N14"], 0.0005)
        self.assertAlmostEqual(result["signal_to_N16_N14_change"], 1.0)

    def test_output_name(self):
        self.assertEqual(output_name(0.38), "upper-D0p38-n16.json")
        self.assertEqual(output_name(0.38, 18), "upper-D0p38-n18.json")

    def test_selects_n16_result_for_continuation(self):
        payload = {
            "status": "complete",
            "parameters": {
                "T": 0.19, "J": -0.2, "Delta": 0.38,
                "omega": 1.0, "h": 0.12, "N": 16,
            },
            "values": {"comparison": {
                "g_equal": 0.4995,
                "depth_below_g_local": 0.0005,
                "N16_minus_N12": 0.0015,
                "N16_minus_NLCE_Aitken": 0.0004,
                "N16_minus_transfer_last3": 0.0006,
            }},
        }
        case = select_case(payload, Path("n16.json"))
        self.assertEqual(case["previous_N"], 16)
        self.assertAlmostEqual(case["g_local"], 0.5)
        self.assertAlmostEqual(case["g_N12"], 0.498)


if __name__ == "__main__":
    unittest.main()
