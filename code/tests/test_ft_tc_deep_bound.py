"""Finite Gibbs controls. Test both numerical envelopes and usable estimators."""
from fractions import Fraction
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))
import ft_tc_deep_adapt as find
import ft_tc_deep_bound as bound
import ft_tc_deep_median as split
import ft_tc_deep_sides as sides
from ft_tc_deep_infer import stencil
from ft_tc_deep_series import Long
from ft_tc_enclosure import S
from ft_tc_scale_field import point, box
from ft_tc_upper_join import verified

RUN = ROOT/"results/runs/2027-01-01-ft-tc-deep"


class Crossing(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.arcs = verified(RUN/"series9.json")
        cls.c = Long(cls.arcs["rows"][0])
        cls.z = cls.arcs["cases"][0]["P"]

    def test_zero_spin_background(self):
        t = point(".125")
        d = self.c.d
        u,capacity = bound.spin_zero(t,d)
        self.assertTrue((u+point(".2")+d/2).lo>0)
        step = point(".0000001")
        p,q = [bound.spin_zero(s,d)[0] for s in (t+step,t-step)]
        self.assertLess(((p-q)/(2*step)-capacity).mag(),point("1e-12").lo)
        self.assertGreater(capacity.lo,0)

    def test_mean_observables(self):
        z = bound.anchor(self.c,self.z,bound.SETTINGS["0.40005"][0])
        with self.assertRaises(ArithmeticError):
            bound.pressure(self.c,z,point("1e-12"))
        ref = verified(RUN/"bound.json")["cases"][0]["stations"]["P"]["best"][".02"]
        w = bound.pressure(self.c,z,point(ref["tau"]))
        self.assertEqual(bound.required(z,w,point(".02")),ref["n"])
        self.assertGreater(w["far_margin"].lo,0)
        self.assertGreater(w["eta"].lo,0)
        intervals = bound.estimate(z,w,ref["n"])
        for k in ("P","Q","raw_U"):
            self.assertEqual(ref["range"][k],intervals[k].pair())
        with self.assertRaises(ArithmeticError):
            bound.estimate(z,w,100)

    def test_same_temperature_estimator(self):
        centered = [.001,-.002,0]
        ordered = [.01,-.01,.02]
        self.assertAlmostEqual(split.recover(centered+ordered,3),.000099)
        self.assertIsNone(split.recover(ordered*100,3))
        self.assertIsNone(split.recover([.005]*100,3))
        with self.assertRaises(ValueError):
            split.recover([float("nan")])
        with self.assertRaises(ValueError):
            split.recover([],6)

    def test_conditional_confidence(self):
        data = verified(RUN/"median.json")
        u = split.setup(self.c,self.z,True)
        z = split.certify(u,point(".02"))
        self.assertEqual(z,data["cases"][0]["stations"]["P"]["drift"]["targets"][".02"])
        self.assertLessEqual(box(z["ordered"]).hi,S//10)
        self.assertGreater(box(z["relative_range"]).lo,point(".98").hi)
        self.assertLess(float(data["sampling"]["any_failure"]),1e-5)

    def test_two_settings(self):
        self.assertAlmostEqual(sides.measured([0]*101,[-.01]*51+[.2]*50),.0001)
        with self.assertRaises(ValueError):
            sides.measured([0]*100,[1]*101)
        with self.assertRaises(ValueError):
            sides.measured([0]*101,[float("inf")]*101)
        ref = verified(RUN/"sides.json")
        self.assertEqual(ref["sampling"],sides.sampling())
        for case in ref["cases"]:
            v = {k:box(w) for k,w in case["bounds"].items()}
            spec = case["targets"][".05"]
            w = sides.setup(v,point(".05"))
            self.assertGreater(w["g_hi"].lo,w["g_lo"].hi)
            z = sides.error(w,spec["N"])
            self.assertLessEqual(max(x.hi for x in z.values()),S//4)
            self.assertGreater(max(x.hi for x in sides.error(w,spec["N"]-sides.GRID).values()),S//4)

    def test_unknown_transition_in_gray_zone(self):
        for t in (".547601",".54769",".547740987"):
            g0 = Fraction(t)
            for outcome in (0,-.01):
                def detector(g):
                    if abs(g-g0)<=Fraction(find.PAD):
                        return outcome
                    return -.008 if g>g0 else .001
                l,r = find.locate(detector)
                self.assertTrue(l<=g0<=r)
                self.assertLess((r-l)/2,Fraction("5e-9"))
        with self.assertRaises(ValueError):
            find.locate(lambda _:float("nan"))

    def test_adaptive_slope(self):
        a = verified(RUN/"adapt.json")
        self.assertEqual(a["stencil_shots"],136)
        self.assertLess(float(a["joint_failure"]),1e-6)
        v = a["rows"][0]
        u = find.certify(self.c,box(v["T"]))
        self.assertEqual(u["w"].pair(),v["w"])
        self.assertGreater(u["rate_low"].lo*find.MINIMUM,56*S)
        z = verified(RUN/"infer.json")["cases"][0]
        best = z["grid"][z["best_index"]]
        self.assertTrue(best["options"][".05"]["ordered"])
        s = stencil(self.c,self.z,point(best["half_step"]))
        self.assertLess(s["gt"].hi,0)
        self.assertLess(s["truncation"].hi,(-s["gt"]).lo//100)


if __name__=="__main__":
    unittest.main()
