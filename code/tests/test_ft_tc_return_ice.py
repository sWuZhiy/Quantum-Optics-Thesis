"""Independent checks on the cold strip bounds and the saved trial vectors."""
import gzip
import hashlib
import json
import sys
import unittest
from fractions import Fraction as F
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "src"))
import ft_tc_return_ice as ice

HERE = ROOT / "results/runs/2027-01-02-ft-tc-return/ice"


class ColdReturn(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((HERE / "cold.json").read_text(encoding="utf-8"))
        cls.inputs = {}
        with gzip.open(HERE / "trials.jsonl.gz", "rt", encoding="ascii") as proposals:
            for i, line in enumerate(proposals):
                if i in (0, 99, 199):
                    j, cls.inputs[i] = json.loads(line)
                    if j != i:
                        raise ValueError("trial order")

    def test_coverage_and_inputs(self):
        data = self.data
        self.assertTrue(data["passed"])
        self.assertEqual(data["T"], ["0", "0.0625"])
        self.assertEqual(len(data["rows"]), 200)
        for path in (HERE / "trials.jsonl.gz", Path(ice.__file__)):
            name = path.relative_to(ROOT).as_posix()
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            self.assertEqual(digest, data["hashes"][name])
        for i, row in enumerate(data["rows"]):
            a = F(".39") + F(i, 40000)
            self.assertEqual(list(map(F, row["delta"])), [a, a + F(1, 40000)])
            self.assertLess(F(row["edge"]), F(".032"))
            self.assertGreater(F(row["gain_min"]), 0)
            self.assertGreater(F(row["trial"]["thermal"]), 0)
            self.assertLess(F(row["P_max"]), F(".005435"))
            self.assertLess(F(row["abs_Q_max"]), F("2.14e-7"))

    def test_replay(self):
        self.assertEqual(ice.uniform(), self.data["uniform"])
        for i, anchor in self.inputs.items():
            self.assertEqual(ice.cell(i, anchor), self.data["rows"][i])

    def test_no_duplicate_vectors_or_false_ground(self):
        a, b, h, _ = ice.cell_input(0)
        anchor = self.inputs[0]
        frame = anchor["trial"].copy()
        frame[7] = frame[1]
        with self.assertRaisesRegex(ArithmeticError, "Gram"):
            ice.trial_bounds(a, b, h, frame)
        with self.assertRaisesRegex(ArithmeticError, "ground inertia"):
            ice.six_bounds(a, b, h*h, dict(anchor, ground=[0, 0]))

    def test_frame_rayleigh_energies(self):
        # Compute directly from ±1 spins and unordered edges of the flip graph.
        a, b, h, _ = ice.cell_input(99)
        frame = self.inputs[99]["trial"]
        ground, shifts, _ = ice.trial_bounds(a, b, h, frame)
        for d, reference in zip((a, b), ground, strict=True):
            for j, vector in enumerate(frame):
                diag, off = 0, 0
                for i, vi in enumerate(vector):
                    s = [1 if i & (1 << k) else -1 for k in range(7)]
                    diag += vi**2 * sum(F(1 - s[k]*s[k-1], 5) + d*(s[k]+1)/2
                                       for k in range(7))
                    off += vi * sum(vector[i ^ (1 << k)] for k in range(7) if s[k] == 1)
                energy = (diag - h*off) / sum(u*u for u in vector)
                if j == 0:
                    self.assertEqual(energy, reference)
                else:
                    self.assertLessEqual(energy - reference - F(".8") - d, shifts[j-1])

    def test_unsplit_inertia(self):
        # Probe interior x away from interpolation nodes, without symmetry reduction.
        d, x = F(".39"), F(".02001")
        for band in self.data["uniform"]["first"] + self.data["uniform"]["higher"]:
            energy = F(band["intercept"]) + F(band["slope"])*x
            mult = lcm(10, d.denominator, 2*x.denominator, energy.denominator)
            raw = ice.determinant(6, d, x, energy, mult, False, True)
            self.assertEqual(raw, band["rank"])


if __name__ == "__main__":
    unittest.main()
