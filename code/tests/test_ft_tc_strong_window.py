"""Independent checks on the high-temperature scaling and two heating sections."""
from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))

from ft_tc_bridge_thermal import response
from ft_tc_enclosure import I, S, ZERO, quartic_box
from ft_tc_scale_field import point, box, power
from ft_tc_strong_window import ORDER, shifted_margin
from ft_tc_strong_window_bounds import limits
from ft_tc_strong_window_cold import cold
from ft_tc_strong_window_cover import ALL, audit, transform
from ft_tc_strong_window_nodes import node, roots
from ft_tc_upper_join import verified


class StrongHeating(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.folder = ROOT/"results/runs/2027-01-01-ft-tc-strong"
        cls.record = verified(cls.folder/"window.json")

    def test_highest_mode_on_largest_grid(self):
        # T_255(cos(theta_i))=(-1)^i sin(theta_i) at roots of T_256.
        rows = [[(-1)**i*(1-u*u).sqrt()] for i,u in enumerate(roots(256))]
        coeff = transform(rows)
        for s in (-1,1):
            v = sum((w[0]*s**i for i,w in enumerate(coeff)),ZERO)
            self.assertFalse((v-s).sign())
            self.assertLess(v.hi-v.lo,10**16)

    def test_infinite_temperature_free_spin_limit(self):
        # At beta=0 with beta*h=3 sqrt(y), ell=cosh(3 sqrt(y)/2).
        spec = ALL["hot"]._replace(degree=8)
        field,z,f = node(spec,ZERO)
        self.assertFalse((z-point("1.125")).sign())
        self.assertFalse((f-point(".421875")).sign())
        y = point(".02")
        u = 3*y.sqrt()/2
        actual = ((u.exp()+(-u).exp())/2)
        ring = (3*point("1.125")*y).exp()-power(actual,3)
        self.assertFalse((ring-field["ring"].interval(y)).sign())

    def test_transfer_coefficients_against_spin_flips(self):
        # Independent path calculation, including the nontrivial kappa=3 factor.
        for name,spec in ALL.items():
            data = verified(self.folder/f"window-{name}.json")
            i = spec.n//2
            v,w = spec.geometry()
            beta = v+w*roots(spec.n)[i]
            k = point("3") if spec.mode=="hot" else beta
            z,f = [I(*pair) for pair in data["rows"][i][-2:]]
            d,t = point(spec.label),beta.inv()
            self.assertFalse((z*beta/(k*k)-response(t,d).v).sign(),name)
            self.assertFalse((f*power(beta,3)/power(k,4)-quartic_box(t,d,"beta").v).sign(),name)

    def test_coverage_and_rejection(self):
        self.assertTrue(self.record["passed"])
        for row in self.record["sections"]:
            edge = F(50,3)
            for name,panel in zip(ORDER[row["delta"]],row["panels"],strict=True):
                spec = ALL[name]
                self.assertEqual(edge,F(spec.b1))
                edge = F(spec.b0)
                self.assertEqual(panel["name"],name)
                self.assertEqual(panel["ellipse"],limits(spec))
                self.assertEqual(panel["summary"],audit(spec,panel["coverage"]))
                bad = deepcopy(panel["coverage"])
                bad[0]["checks"]["z"] = "-1"
                with self.assertRaises(ArithmeticError):
                    audit(spec,bad)
            self.assertEqual(edge,0)

    def test_global_domain_and_thermal_orientation(self):
        for row in self.record["sections"]:
            label = row["delta"]
            self.assertEqual(row["zero_field"],cold(label))
            self.assertLess(box(row["zero_field"]["cold"]["F"]).hi,0)
            d,t = point(label),box(row["T_plus"])
            self.assertFalse(quartic_box(t,d,"beta").v.sign())
            self.assertGreater(box(row["F_T"]).lo,0)
            self.assertLess(box(row["g_T"]).hi,0)
            self.assertLess(box(row["g_min"]).hi,box(row["g_lower"]).lo)
            u = box(row["T_min"])
            self.assertFalse(response(u,d).d.sign())
            self.assertLess(response(u,d).dd.hi,0)
            for name,direction in (("T_entry",1),("T_exit",-1)):
                sample = row["continuous_example"]
                v = response(box(sample[name]),d)
                self.assertEqual(v.d.sign(),direction)
                self.assertFalse((v.v-1/(16*power(box(sample["g"]),2))).sign())

    def test_reference_compatible_with_independent_slice(self):
        other = ROOT/"results/runs/2027-01-01-ft-tc-deep/slice_refined.json"
        for sample in verified(other)["cases"]:
            label = sample["delta"]
            d,t = point(label),point(".125")
            shift = shifted_margin(label,quartic_box(t,d,"beta").v)
            self.assertGreater(shift.lo,0)
            self.assertGreater((box(sample["values"]["M"])-response(t,d).v-shift).lo,0)
