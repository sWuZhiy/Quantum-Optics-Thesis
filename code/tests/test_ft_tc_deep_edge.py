"""Check rational residues, ground-state calibration, and local a4 witnesses."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))

import ft_tc_deep_edge as edge
from ft_tc_deep_edge_rings import F, EDGE, leading, residues, quartic, scaled_correction
from ft_tc_bridge_thermal import box, point
from ft_tc_upper_join import verified


class ColdEdgeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = ROOT/"results/runs/2027-01-01-ft-tc-deep"
        cls.record = verified(folder/"edge.json")
        cls.reference, = verified(folder/"window.json")["sections"]

    def test_residues_against_high_temperature_trace(self):
        # At infinite temperature the first terms involve only Tr(sum X)^2 and ^4.
        for d in map(F,edge.FIELDS):
            for n in (3,4):
                q = residues(n,d)
                self.assertEqual(sum(s for _,_,s,_,_ in q),0)
                self.assertEqual(sum(-e*s for e,_,s,_,_ in q),F((1<<n)*n,8))
                self.assertEqual(sum(t for _,_,_,t,_ in q),0)
                self.assertEqual(sum(w-e*t for e,_,_,t,w in q),0)
                self.assertEqual(sum(e**2*t/2-e*w for e,_,_,t,w in q),0)
                self.assertEqual(sum(e**2*w/2-e**3*t/6 for e,_,_,t,w in q),
                                 F((1<<n)*(3*n*n-2*n),384))

    def test_saturation_and_tail(self):
        self.assertEqual(leading(EDGE),(F(3625,1728),-F(25,96)))
        first,*_,last = self.record["cases"]
        self.assertIsNone(last["T_minus"])
        for k in ("T_minus","T_plus"):
            self.assertFalse((box(first[k]["T"])-box(self.reference[k])).sign())
        self.assertLess(box(self.record["right_derivative"]["width_delta"]).hi,0)
        self.assertLess(scaled_correction(EDGE)[0].hi,0)
        self.assertGreater(box(last["ratio_to_first"]["width"]).lo,point("1.10").hi)
        self.assertLess(box(last["ratio_to_first"]["width"]).hi,point("1.11").lo)

    def test_tiny_offsets(self):
        upper = point(".06")
        for z in self.record["witnesses"]:
            d = EDGE+F(z["delta_offset"])
            a,b = map(point,z["beta"])
            self.assertLess(quartic(a,d).v.hi,0)
            self.assertGreater(quartic(b,d).v.lo,0)
            self.assertGreater(quartic(box(z["beta"]),d).d.lo,0)
            self.assertLess(box(z["T"]).hi,upper.lo)
            upper = box(z["T"])

    def test_path_comparison(self):
        last = self.record["cases"][-1]
        self.assertEqual(edge.compare(EDGE),last["checks"])
        self.assertEqual(edge.probe(EDGE),last["probe"])
        probe = last["probe"]
        x,v = [box(probe[k]) for k in ("x","v")]
        # Direct evaluation of v*u*(u-x)^2 at its intervening maximum u=x/3.
        y = x/3
        self.assertFalse((v*y*(x-y)*(x-y)-box(probe["barrier"])).sign())
        with self.assertRaises(ArithmeticError):
            residues(2,EDGE)


if __name__=="__main__":
    unittest.main()
