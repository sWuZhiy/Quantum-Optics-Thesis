"""Microscopic equilibrium counterexample and independently evaluated traces."""
import hashlib
import json
from decimal import Decimal as D, localcontext
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"code/src"))
from ft_tc_peak_control import amplitudes, levels, log_two, pair


class PeakControlTests(unittest.TestCase):
    def test_site_weights_and_gaussian_majorant(self):
        with localcontext() as ctx:
            ctx.prec = 75
            lo, hi = map(D, log_two().pair())
            self.assertLess(lo, D(2).ln())
            self.assertLess(D(2).ln(), hi)
            for k in (2, 3):
                states = levels(k, D(0))
                weights = [n*(-e).exp() for n, e, m in states]
                for w, ref in zip(weights, (8, 8, 10, 10, 2, 2), strict=True):
                    self.assertLess(abs(w-ref), D("1e-69"))
                double_factorial = 1
                for j in range(1, 9):
                    double_factorial *= 2*j-1
                    moment = sum(w*m**(2*j) for w, (_, _, m) in zip(weights, states))/40
                    if j < 3:
                        self.assertLess(abs(moment-double_factorial), D("1e-69"))
                    else:
                        self.assertLess(moment, double_factorial)

    def test_peak_order_and_degeneracy(self):
        data = amplitudes()
        self.assertGreater(D(data["k2"]["separation_linear"][0]), D(".01274"))
        self.assertLess(D(data["k3"]["separation_linear"][1]), D("-.00536"))
        linear = data["tuned"]["separation_linear"]
        self.assertLessEqual(D(linear[0]), 0)
        self.assertGreaterEqual(D(linear[1]), 0)
        self.assertLess(D(data["tuned"]["separation_quadratic"][1]), D("-.0775"))
        self.assertGreater(D(data["tuned"]["cancellation_fraction_linear"][0]), 0)

    def test_direct_single_site_trace(self):
        p = ROOT/"results/runs/2027-01-01-ft-tc-peaks/control.json"
        result = json.loads(p.read_bytes())
        for path, digest in result["hashes"].items():
            self.assertEqual(hashlib.sha256((ROOT/path).read_bytes()).hexdigest(), digest)
        self.assertEqual(result["enclosures"], amplitudes())
        for label, row in result["enclosures"].items():
            estimate = pair(label, D("1e-6"))
            self.assertEqual(result["probes"][label]["1e-6"], estimate)
            key = "separation_quadratic" if label == "tuned" else "separation_linear"
            self.assertLess(abs(D(estimate["scaled"])/D(row[key][0])-1), D("2e-5"))


if __name__ == "__main__":
    unittest.main()
