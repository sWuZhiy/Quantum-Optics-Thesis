"""Low-temperature residues, independent trace check, and global endpoint alignment."""
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_bridge_thermal import response
from ft_tc_crossing_strip_edge_grid import segment, SPEC, hashes, digest
from ft_tc_crossing_strip_edge_join import run as join
from ft_tc_crossing_strip_edge_local import EdgeStrip, EdgeSlope, EDGE
from ft_tc_crossing_strip_edge_peaks import audit as audit_edge
from ft_tc_crossing_strip_edge_quartic import band, T0
from ft_tc_crossing_strip_local import Family, DOMAIN
from ft_tc_crossing_strip_order import bending
from ft_tc_crossing_strip_upper_grid import hashes as upper_hashes
from ft_tc_crossing_strip_upper_local import UpperStrip, UpperSlope
from ft_tc_crossing_strip_upper_peaks import audit as audit_upper
from ft_tc_enclosure import quartic_box, I, ONE, S
from ft_tc_open_trace import short_trace
from ft_tc_scale_field import point, box, power
from ft_tc_upper_join import verified

RUN = ROOT/"results"/"runs"/"2027-01-02-ft-tc-crossing"/"strip"


class AcrossEdge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.family = Family(RUN)

    def test_merged_poles_against_local_response(self):
        for label in (".3985",".39965",".399999999",".4"):
            d = point(label)
            c = band(d,True)
            self.assertEqual(c["pair3"].lo,48*S)
            self.assertEqual(c["pair4"].lo,64*S)
            f = c["F0"]+c["z4"]*c["scaled"]/T0
            a = 1/(4*(d+point(".8")))+c["z4"]*c["S"]
            self.assertEqual((f-quartic_box(T0,d,"beta").v).sign(),0)
            self.assertEqual((a-response(T0,d).v).sign(),0)
        self.assertRaises(ArithmeticError,band,point(".40001"))

    def test_extrapolation_and_delta_derivative(self):
        for c,w,d,t in ((EdgeStrip,EdgeSlope,".39993",".0645"),
                         (UpperStrip,UpperSlope,".400064",".1285")):
            u,v = point(d),point(t)
            s = c(self.family,u).at(v)
            z = w(self.family,u).at(v)
            direct = quartic_box(v,u,"delta")
            self.assertEqual((s.a[1][0]-direct.v).sign(),0)
            self.assertEqual((z.a[1][0]-direct.d).sign(),0)
            self.assertEqual((s.a[0][0]+response(v,u).v).sign(),0)

    def test_trace_center_and_field_scaling(self):
        t = point(".125")
        n = 2
        d = point(".4")
        y = segment(t.inv(),n)
        raw = short_trace(t,d,n,None,SPEC.degree)
        factor = (-t.inv()*n*point(".4")).exp()
        self.assertTrue(all(not (x-v*factor).sign() for x,v in
                            zip(y.t,raw,strict=True)))

    def test_remote_sources_and_replays(self):
        for name,compute in (("edge",hashes),("upper",upper_hashes)):
            a = verified(RUN/name/"status.json")
            self.assertEqual(a["phase"],"complete")
            self.assertEqual(a["complete"],256)
            self.assertEqual(a["hashes"],compute())
            self.assertEqual(a["sha256"],digest(RUN/name/"grid.jsonl.gz"))
        a = verified(RUN/"upper-join.json")
        self.assertEqual(len(a["checks"]),2)
        for row in a["checks"]:
            self.assertEqual(len(row["current"]),10)
            for k,v in row["reference"].items():
                self.assertFalse((box(v)-box(row["current"][k])).sign())

    def test_bending_and_peak_windows(self):
        for name,check in (("edge",audit_edge),("upper",audit_upper)):
            data = verified(RUN/(name+"-peaks.json"))
            self.assertGreater(F(bending(data)["minus_g_TT"]),F(".139"))
            cells = [{k:box(v) for k,v in r.items()} for r in data["cells"]]
            self.assertEqual(check(cells)["lower"],data["lower"])

    def test_midpoint_unique_and_coordinates(self):
        record = verified(RUN/"order.json")
        q = record["halfway"]
        self.assertEqual([box(v["difference"]).sign() for v in q["endpoints"]],[1,-1])
        self.assertLess(box(q["difference_d"]).hi,0)
        self.assertLess(box(q["theta_g"]).hi,S//2)
        d = verified(RUN/"upper-join.json")
        for k in ("theta_T","theta_g"):
            self.assertLess(box(d["order"]["derivatives"][k]).hi,0)
        self.assertLess(box(d["order"]["bounds"]["theta_g"]).hi,S//2)
        self.assertGreater(box(d["order"]["bounds"]["theta_T"]).hi,S//2)

    def test_edge_cold_and_joint(self):
        d = verified(RUN/"edge-join.json")
        new = join(RUN)
        for k in ("delta","bounds","d_dDelta","cold","edge"):
            self.assertEqual(d[k],new[k])
        self.assertEqual(d["delta"],I(DOMAIN.lo,EDGE.hi).pair())
        self.assertLess(box(d["cold"]["scaled"]).hi,0)
        for f in ("edge-cold","upper-cold"):
            for v in verified(RUN/(f+".json"))["cells"]:
                self.assertGreater(min(map(F,v["margins"].values())),0)


if __name__=="__main__":
    unittest.main()
