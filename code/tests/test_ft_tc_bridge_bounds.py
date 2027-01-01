"""Check exact interpolation tails and failure modes of the bridge budgets."""
from fractions import Fraction as Rat
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
import ft_tc_bridge_bounds as bridge


class BridgeBoundTests(unittest.TestCase):
    def test_domains_and_majorants(self):
        data = bridge.panel()
        self.assertEqual(data["grid"], [64, 32])
        self.assertEqual(data["bounds"], [".137", ".19", ".39", ".40026"])
        self.assertEqual((data["q"], data["c"], data["x_R"]), ("2", "1", ["1.6", "1.65"]))
        for i, axis in enumerate(("beta", "delta")):
            rec = data["axis"][axis]
            u = rec["limits"]
            self.assertGreater(Rat(u["margin_min"]), 0)
            self.assertGreater(Rat(u["gap_min"]), Rat(".67"))
            self.assertLess(Rat(u["b"]), 1)
            self.assertLess(Rat(rec["small"]["F"]), data["RF"][i])
            for key in ("W", "shift", "trace", "H", "ring"):
                self.assertLess(Rat(rec["field"][key]), data["field_bounds"][i])

    def test_tensor_error_uses_physical_derivatives(self):
        # Sum the geometric and k^2-weighted tails exactly, without using
        # the majorizing ratio test in the certificate.
        def exact(n, r, m):
            t = 1/Rat(r)
            value = 4*m*t**n/(1-t)
            derivative = value*(n*n+2*n*t/(1-t)+t*(1+t)/(1-t)**2)
            return value, derivative

        eb, db = exact(64, "4.5", 10**6)
        ed, dd = exact(32, "64", 10**5)
        gb = 2/(1/Rat(".137")-1/Rat(".19"))
        gd = 2/(Rat(".40026")-Rat(".39"))
        data = bridge.panel()
        err = {k: Rat(v) for k, v in data["error_upper"].items()}
        self.assertGreaterEqual(err["F"], ed+64*eb)
        self.assertGreaterEqual(err["F_beta"], gb*(db+2*64**3*ed))
        self.assertGreaterEqual(err["F_delta"], gd*(dd+2*32**3*eb))
        self.assertGreaterEqual(err["F_beta_beta"], 4*10**6*gb**2*64**4/Rat("4.5")**64)
        for key, bound in err.items():
            self.assertLess(bound, Rat(data["budget"][key]))

    def test_refuse_unisolated_branch(self):
        t0, t1, d0, d1 = map(Rat, bridge.BOUNDS)
        with self.assertRaisesRegex(ArithmeticError, "Rouche isolation"):
            bridge.spectral_bounds((1/t1, 1/t0), (d0, d1), Rat("4.5"), "beta", ".001")

    def test_refuse_uncovered_field_and_optimistic_limits(self):
        for name, value, diagnostic in (
            ("X_END", bridge.OUTER, "field radius"),
            ("FIELD_MAX", (10**22, 2*10**18), "field bound"),
            ("F_MAX", (10**5, 10**5), "quartic bound"),
            ("GRID", (32, 32), "budget"),
        ):
            with self.subTest(name=name), patch.object(bridge, name, value):
                with self.assertRaisesRegex(ArithmeticError, diagnostic):
                    bridge.panel()


if __name__ == "__main__":
    unittest.main()
