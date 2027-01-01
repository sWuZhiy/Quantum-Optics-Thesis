"""Regression checks on continuous covers, thermal branch, and trace inequalities."""
import copy
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
import ft_tc_bridge as bridge
import ft_tc_bridge_thermal as heat
import ft_tc_bridge_jump as jump
import ft_tc_bridge_rings as rings
from ft_tc_bridge_thermal import point,box
from ft_tc_enclosure import I,ONE,ZERO,scaled
from ft_tc_global import P
from ft_tc_pair_trace import trace

BASE=bridge.ROOT/"results"/"runs"/"2027-01-01-ft-tc-bridge"


def read(name):
    return json.loads((BASE/(name+".json")).read_bytes())


class BridgeTests(unittest.TestCase):
    def test_reject_invalid_cover(self):
        doc=read("proof")
        self.assertEqual(bridge.audit(doc),doc["summary"])
        for issue in ("sign","field","origin","gap","nodes"):
            data=copy.deepcopy(doc)
            first=next(r for r in data["cells"] if "fields" in r)
            if issue=="sign":
                data["signs"][0]["cells"][0]["bound"]=["-1","0"]
            if issue=="field":
                first["fields"][-1]["x"][1]="1.5"
            if issue=="origin":
                first["fields"][0]["schur"]["det"]="0"
            if issue=="gap":
                data["cells"].pop()
            if issue=="nodes":
                data["model"]["grid"][0]=16
            with self.subTest(issue=issue),self.assertRaises(ArithmeticError):
                bridge.audit(data)

    def test_response_and_temperature_direction(self):
        for t,d,sign in ((".112",".40025",1),(".13",".40024",1),(".5",".40026",-1)):
            t,d=point(t),point(d)
            s=heat.response(t,d)
            self.assertEqual((heat.sextic_box(t,d)["a2"]+s.v).sign(),0)
            self.assertEqual(s.d.sign(),sign)
            u=point("1e-9")
            fd=(heat.response(t+u,d).v-heat.response(t-u,d).v)/(2*u)
            self.assertLess((s.d-fd).mag(),scaled("1e-14"))

    def test_reentry_and_control(self):
        doc=read("thermal")
        self.assertEqual(json.loads(json.dumps(heat.itinerary())),doc["plan"])
        self.assertEqual(heat.local_witnesses(read("thermal-check")),doc["rows"])
        self.assertLess(box(doc["switch"]["example_spinodal"]["a4"]).hi,0)
        with self.assertRaises(ArithmeticError):
            heat.itinerary(g=point(".548"))
        with self.assertRaisesRegex(ArithmeticError,"hot tail"):
            heat.itinerary(edges=(".10",".1196",".36",".60"))

    def test_monotonic_and_heat(self):
        doc=read("jump")
        self.assertEqual(jump.monotonicity(),doc["monotonic"])
        self.assertEqual(rings.refine(doc),read("rings")["refined"])
        self.assertGreater(box(doc["example"]["spinodal_minus_T"]).lo,0)

    def test_parabola_detects_interior_contact(self):
        a=point(".00005")
        # det/x=(x-a)^2, exactly zero at a, strictly positive away.
        det=P([ZERO,a*a,-2*a,ONE])
        self.assertTrue(jump.exclude(det,I(0,a.lo//2)))
        with self.assertRaises(ArithmeticError):
            jump.exclude(det,I(0,2*a.lo))

    def test_direct_periodic_trace_on_double_bond(self):
        t,d=point(".129"),point(".40024")
        for h in (ZERO,point(".0038")):
            z=rings.periodic(2,t,d,h)
            ref=trace(t.inv(),d,h,h)
            self.assertEqual((z-ref).sign(),0)
            self.assertLess(z.hi-z.lo,scaled("1e-40"))

    def test_moment_thresholds(self):
        for y,sign in [(".999999999999","NP"),("1.000000000001","SR")]:
            s=[rings.power(point(y),m)+rings.power(point(".1"),m) for m in (6,7)]
            self.assertEqual(rings.decision(*s,point("1e-20")),sign)
        with self.assertRaises(ArithmeticError):
            rings.decision(ONE+point("1e-6"),ONE+point("1e-7"),point("1e-20"))


if __name__=="__main__":
    unittest.main()
