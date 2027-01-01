"""Unit checks of the measurement interface, using deterministic test signals only."""
from pathlib import Path
import sys
import unittest
from fractions import Fraction

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))
from ft_tc_deep_protocol import estimate, run
from ft_tc_upper_join import verified

RUN = ROOT/"results/runs/2027-01-01-ft-tc-deep"


class Design(unittest.TestCase):
    def test_combined_budget(self):
        record = run(RUN)
        expected = verified(RUN/"protocol.json")
        # A fresh checkout records its own HEAD and Python version. Keep
        # every scientific value and source/input digest in the comparison.
        for key in ("base","python"):
            self.assertTrue(record.pop(key))
            self.assertTrue(expected.pop(key))
        self.assertEqual(record,expected)
        self.assertEqual(record["all_preparations"],3011)
        self.assertLess(float(record["any_failure"]),1e-6)

    def test_interface_with_artificial_steps(self):
        # Deliberately unrelated to a Gibbs distribution. Checks arithmetic,
        # sign and the number of measurements, without simulating physics.
        for plans in verified(RUN/"protocol.json")["groups"].values():
            for v in plans:
                control = v["plan"]
                calls = []
                t0 = Fraction(v["temperature"])
                g0 = (Fraction(control["left"])+Fraction(control["right"]))/2
                def read(stage,t,g):
                    self.assertIn(stage,("center","side","slope"))
                    self.assertIsInstance(g,Fraction)
                    calls.append(stage)
                    return -.04 if g>g0-(t-t0)/400 else .0002
                z = estimate(v,control["N"],read)
                self.assertEqual(len(calls),v["independent_preparations"])
                self.assertAlmostEqual(z["P"],.04**2-.0002**2)
                self.assertTrue(z["g_pair"][0]<float(g0)<z["g_pair"][1])
                if "slope_step" in v:
                    self.assertAlmostEqual(z["Q_indirect"]/(z["P"]*float(2*t0/g0)/400),1,delta=.003)
                else:
                    self.assertNotIn("Q_indirect",z)

    def test_fail_closed(self):
        d = verified(RUN/"protocol.json")["groups"][".05"][0]
        with self.assertRaises(ValueError):
            estimate(d,12,lambda *args:0)
        with self.assertRaises(ArithmeticError):
            estimate(d,d["plan"]["N"],lambda *args:.0002)


if __name__=="__main__":
    unittest.main()
