"""Independent exact placement and power checks on blind center localization."""
from fractions import Fraction as F
import math
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))
import ft_tc_deep_center as center


class BlindCenter(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = ROOT/"results/runs/2027-01-01-ft-tc-deep"
        cls.ref = center.verified(folder/"sides.json")["cases"]
        cls.groups = center.verified(folder/"center.json")["groups"]

    def test_endpoints_and_adversarial_gray_zone(self):
        for key,group in self.groups.items():
            for case,u in zip(self.ref,group["rows"],strict=True):
                plan = center.Design(**u["plan"])
                self.assertEqual(center.certify(case,key,plan),u)
                z = case["targets"][key]["settings"]
                for true in map(F,case["bounds"]["g"]):
                    for adversary in (-1,1):
                        def probe(m):
                            return -1 if m>true+adversary*F(plan.pad) else 0
                        l,r = center.locate(probe,plan)
                        self.assertLessEqual(l,true)
                        self.assertLessEqual(true,r)
                        self.assertLess((r-l)/2,F(u["g_radius"][1]))
                        requests = center.requests(probe,plan,u["offset"])
                        for field,q in zip(("g_lo","g_hi"),requests,strict=True):
                            self.assertLess(F(z[field][0]),q-F(plan.g_error))
                            self.assertGreater(F(z[field][1]),q+F(plan.g_error))

    def test_uniform_power(self):
        for group in self.groups.values():
            for u in group["rows"]:
                n = u["plan"]["N"]
                t = float(u["temperature"])-float(u["plan"]["T_error"])
                pref = math.exp(.5/t)
                self.assertGreater(float(u["rate_smear"][0])*n-.5/t,56)
                for sign in ("low","high"):
                    rate = float(u["rate_"+sign][0])
                    self.assertGreater(n*rate,56)
                    factor = (math.e*math.sqrt(math.pi)/(2*math.sqrt(float(u["w"][0])))
                              if sign=="low" else
                              2*math.e*float(u["H_max"][1])*math.sqrt(n/t))
                    self.assertLess(2*math.exp(-56)+factor*pref*math.exp(-rate*n),
                                    float(u[sign][1]))

    def test_reject_unstable_design(self):
        plan = center.PLANS[".05"]["peak"]
        with self.assertRaises(ValueError):
            center.locate(lambda m:math.nan,plan)
        for bad in (plan._replace(steps=17),plan._replace(N=2*10**15),
                    plan._replace(T_error="1e-6"),plan._replace(threshold=".02")):
            with self.assertRaises(ArithmeticError):
                center.certify(self.ref[3],".05",bad)
