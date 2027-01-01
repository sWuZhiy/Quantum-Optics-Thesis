"""Ordering of two weak signals can also arise from a smooth derivative."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"code/src"))
import ft_tc_deep_light as light
from ft_tc_deep_light12_safe import safe_spectrum
import ft_tc_deep_light_order as order

RUN = ROOT/"results/runs/2027-01-01-ft-tc-deep"


class OrderTests(unittest.TestCase):
    def test_partition_ceiling_and_complex_radius(self):
        g, t, _, _ = light.CASES["0.40005"]["P"]
        for n, levels in ((4, 8), (6, 16)):
            s = safe_spectrum(n, .40005, g, levels, verbose=False)
            z = (s.e-s.e.min())/t
            norm = s.multiplicity@np.exp(-order.FRACTION*z)
            cap = order.partition_ceiling(n, g, t)
            self.assertLess(norm, cap)
            p = s.probabilities(t)
            alpha = order.RADIUS/(1-order.RADIUS)
            w = cap**(alpha/(1-order.FRACTION))
            self.assertLess(p@np.exp(alpha*z), w)
            self.assertLess(p@np.exp(2*alpha*z), w*w)
            self.assertLess(w, 2)
            for angle in np.linspace(0, 2*np.pi, 20, endpoint=False):
                u = order.RADIUS*np.exp(1j*angle)
                self.assertGreater(abs(p@np.exp(z*u/(1+u))), 2-w)

    def test_ranking_against_independent_endpoints(self):
        raw = json.loads((RUN/"light.json").read_bytes())
        saved = json.loads((RUN/"light_order.json").read_bytes())
        self.assertEqual(len(saved["rows"]), 8)
        for row in saved["rows"]:
            n, d = row["N"], row["delta"]
            stations = {s["station"]:s for s in raw["rows"] if s["N"] == n and s["delta"] == d}
            reference = np.array([row["P_gap"], row["P_gap"], -row["Q_gap"],
                                  row["P_gap"], -row["Q_gap"]])
            sides = []
            for key in ("P", "Q"):
                f = stations[key]["fine"]
                def direct(step):
                    a = np.array(f["readouts"])
                    return a[f["offsets"].index(step)]-a[f["offsets"].index(-step)]
                sides.append(np.stack([direct(x["h"]) for x in row["contrasts"]]))
            independent = (sides[0]-sides[1])/reference
            expected = np.array([x["signed_over_target"][0] for x in row["contrasts"]])
            # Compare in original units. Subtracting four O(1) readouts
            # in double precision precedes division by the tiny Q gap.
            np.testing.assert_allclose(sides[0]-sides[1], expected*reference, rtol=0, atol=2e-15)
            signs = np.array(row["fine"]["agrees_with_targets"])
            self.assertTrue(np.all((independent > 0) == signs))
            self.assertEqual(signs.tolist(), [n >= 8, n >= 6, True, n >= 6, True])
            self.assertLess(max(row["fine"]["relative_deviation"]), .026)


if __name__ == "__main__":
    unittest.main()
