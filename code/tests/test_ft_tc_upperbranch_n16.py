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
        self.assertEqual(case["g_N14"], 0.499)

    def test_comparison(self):
        case = select_case(self.payload, Path("input.json"))
        result = comparison(case, 0.4995)
        self.assertAlmostEqual(result["depth_below_g_local"], 0.0005)
        self.assertAlmostEqual(result["N16_minus_N14"], 0.0005)
        self.assertAlmostEqual(result["signal_to_N16_N14_change"], 1.0)

    def test_output_name(self):
        self.assertEqual(output_name(0.38), "upper-D0p38-n16.json")


if __name__ == "__main__":
    unittest.main()
