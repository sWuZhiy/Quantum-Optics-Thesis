"""Global fixed-temperature shifts and coefficient identities."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))

import ft_tc_deep_slice as s
import ft_tc_deep_slice_refined as refined
import ft_tc_deep_slice_band as band
import ft_tc_deep_slice_far as far
from ft_tc_deep_slice_nodes import LABELS
from ft_tc_bridge_thermal import box, point, response
from ft_tc_enclosure import quartic_box


class FixedTemperature(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = ROOT/"results/runs/2027-01-01-ft-tc-deep"
        cls.folder = folder
        cls.run_data = s.verified(folder/"slice.json")
        cls.nodes = s.verified(folder/"slice_nodes.json")
        cls.fine = s.verified(folder/"slice_more.json")
        cls.tight = s.verified(folder/"slice_refined.json")
        cls.band = s.verified(folder/"slice_band.json")
        cls.far = s.verified(folder/"slice_far.json")

    def test_independent_temperature_derivatives(self):
        for label,r in zip(LABELS,self.nodes["rows"],strict=True):
            d = point(label)
            a = response(s.T,d)
            f = quartic_box(s.T,d,"beta")
            self.assertFalse((box(r["a"][0])+a.v).sign())
            self.assertFalse((box(r["a_T"][0])+a.d).sign())
            self.assertFalse((box(r["a"][1])-f.v).sign())
            self.assertFalse((box(r["a_T"][1])+s.BETA*s.BETA*f.d).sign())

    def test_optimizers_and_certificates(self):
        for r,z,limit in zip(self.nodes["rows"],self.run_data["cases"],s.CUTS,strict=True):
            self.assertEqual(r["delta"],z["delta"])
            p = s.envelope(r,point(limit))
            self.assertEqual(s.pair(p),z["values"])
            self.assertGreater(p["A"].lo,p["alpha"].hi)
            self.assertLess(p["g"].hi,p["g_local"].lo)
            s.audit(z["cells"],point(limit))
            with self.assertRaises(ArithmeticError):
                s.audit(z["cells"][1:],point(limit))

    def test_bad_field_cut_and_new_side_gain(self):
        row = self.nodes["rows"][-1]
        self.assertEqual(row["delta"],"0.3985")
        with self.assertRaises(ArithmeticError):
            s.envelope(row,point(".00115"))
        ratios = self.run_data["cases"][-1]["ratio_to_first"]
        for k in ("P","Q"):
            self.assertGreater(box(ratios[k]).lo,point("8").hi)

    def test_strict_thermal_margins_and_stationary_barrier(self):
        for z in self.tight["cases"]:
            label = z["delta"]
            ref, = [c for c in self.run_data["cases"] if c["delta"]==label]
            node, = [r for r in self.nodes["rows"] if r["delta"]==label]
            if label==self.fine["delta"]:
                for key in ("a","a_T"):
                    for a,b in zip(node[key],self.fine[key][:7],strict=True):
                        self.assertFalse((box(a)-box(b)).sign())
                node = self.fine
            x = {k:box(v) for k,v in z["values"].items()}
            y = refined.analyze(node,ref["values"],x["cut"],x["kappa"])
            self.assertEqual(s.pair(y),z["values"])
            self.assertGreaterEqual((x["M"]-x["A"]).lo,x["kappa"].hi)
            self.assertGreater(x["kappa"].lo,0)
            self.assertLess(x["saddle"].hi,x["x"].lo)
            self.assertLess((x["x"]*point("1.1")*point("1.1")).hi,x["cut"].lo)
            s.audit(z["cells"],x["cut"])

    def test_exact_sextic_barrier(self):
        # R=1+v*(2*xc*x-x^2) has a nonzero saddle at xc/3.
        xc,v = point(".003"),point(".02")
        def profile(x,j=0):
            if j==0:
                return 1+v*x*(2*xc-x)
            return 2*v*(xc-x) if j==1 else -2*v
        y,h = refined.saddle(profile,xc,1+v*xc*xc)
        self.assertFalse((y-xc/3).sign())
        self.assertFalse((h-4*v*xc*xc*xc/27).sign())

    def test_temperature_band(self):
        self.assertEqual(self.band["cases"],band.run(self.folder)["cases"])
        self.assertEqual(self.far["T"],self.band["T"])
        for record,z,local in zip(self.far["cases"],self.tight["cases"],
                                  self.band["cases"],strict=True):
            d = point(record["delta"])
            self.assertEqual(record["bounds"],far.bounds(d,box(record["A"])))
            self.assertEqual(record["delta"],z["delta"])
            self.assertEqual(record["delta"],local["delta"])
            self.assertEqual(record["A"],z["values"]["A"])
            self.assertEqual(record["far"],z["values"]["kappa"])
            self.assertLess((box(record["A"])-box(z["values"]["M"])).hi,0)
            s.audit(record["cells"],point(record["cut"]))
            for label in ("Rt","grad","b"):
                self.assertGreater(box(local[label]).lo,0)
            for t in map(point,self.band["T"]):
                self.assertFalse((box(local["Rt"])-response(t,d).d).sign())
                self.assertFalse((box(local["a"][1])-quartic_box(t,d).v).sign())
            self.assertLess(box(local["entropy_dt"]).hi,band.EPS.lo)


if __name__=="__main__":
    unittest.main()
