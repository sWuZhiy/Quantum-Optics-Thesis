"""A common P0 must be used in the thermal reference and the two-size readout."""
import sys
from pathlib import Path
import unittest
from itertools import product

sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_descent_accuracy import accuracy_bounds


class Accuracy(unittest.TestCase):
    def test_corner_problem(self):
        for truth in [(2.3,2.5),(1.2,1.6)]:
            for p in [(2.4,2.54),(1.32,1.35)]:
                for r in (.1,.3,.5,1.):
                    p0 = (1.95,2.04)
                    values = [r*abs(t-b)-abs(a-t) for t,b,a in product(truth,p0,p)]
                    self.assertAlmostEqual(accuracy_bounds(truth,p0,p,r),min(values))

    def test_different_requirements(self):
        t = (1.09,1.10)
        b = (.99,1.01)
        p = (1.11,1.16)
        self.assertLess(accuracy_bounds(t,b,p,.5),0)
        self.assertGreater(accuracy_bounds(t,b,p,1.),0)
        self.assertLess(accuracy_bounds(t,b,(.95,.98),1.),0)


if __name__=="__main__":
    unittest.main()
