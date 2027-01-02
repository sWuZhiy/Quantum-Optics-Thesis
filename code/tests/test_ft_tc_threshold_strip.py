"""Verification checks for the continuous Delta=.37 through .38 pressure strip."""
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))

from ft_tc_threshold_strip_grid import sample, transform
from ft_tc_threshold_strip_field import (G, FIELD, Family, Section, TEMP, pt,
    scaled, box, I, S, verified, contiguous, valdot)
from ft_tc_threshold_strip_cover import HEAT, RIGHT, trace_bound
from ft_tc_threshold_strip_far import LEVELS, LABELS, support
from ft_tc_threshold_strip_cold import count
from ft_tc_return_mechanism_ring import Spectrum


class Strip(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        names=("grid","bounds","hot","far","cold","witness","cover","gain","contrast","branch","window")
        cls.data={n:verified(FIELD/(n+".json")) for n in names}

    def test_cold_and_refined_integer_rays(self):
        cold=self.data["cold"]
        self.assertEqual(cold["beta_min"],11)
        self.assertLess(F(cold["uniform"]["absQ"]),F(".00005015"))
        rows=[r for r in self.data["gain"]["rows"] if "vector" in r]
        for a in (cold["rows"][0],cold["rows"][-1],rows[0],rows[-1]):
            v,h=a["vector"],F(a["h"])
            norm=sum(w*w for w in v)
            link=sum(w*v[i^(1<<j)] for i,w in enumerate(v) for j in range(8))
            for d,e,m in zip(*(map(F,a[k]) for k in
                               ("delta","E7","m" if "m" in a else "slope")),strict=True):
                diagonal=sum(w*w*(d*i.bit_count()+F(2,5)*
                             (i^(((i<<1)&255)|(i>>7))).bit_count()) for i,w in enumerate(v))
                trial=(diagonal-h*link/2)/norm
                self.assertGreater(e-trial,m*h*h)
                self.assertEqual(count(7,d,h*h,e,True),0)
                if "upper_x" in a:
                    x=F(a["upper_x"])
                    self.assertEqual(count(7,d,x,-7*m*x,True),0)

    def test_off_grid_coefficients(self):
        f=Family()
        b,d=pt("7.62137"),pt(".37473")
        c=Section(f,d)
        direct=transform(b,d,sample(b,d))
        serial=[valdot(a,c.w)+valdot(r,c.z)*c.v+e
                for a,r,e in f.local(b.lo,b.hi)[::2]]
        self.assertEqual(len(serial),116)
        for index,(u,v) in enumerate(zip(serial,direct,strict=True)):
            self.assertLessEqual(max(u.lo,v.lo),min(u.hi,v.hi),index)

    def test_disjoint_ring_diagnostic(self):
        # A finite ring is a regression diagnostic, not an infinite-chain error bound.
        w=self.data["witness"]
        for d,i in ((.37,0),(.375,200),(.38,399)):
            ring=Spectrum(10,d,.105,16)
            for j,temp in enumerate(w["temperatures"]):
                trial=ring.arc(float(temp))
                data=w["rows"][i]["data"][j]
                for name in ("P","Q"):
                    l,h=map(float,data[name])
                    self.assertLess(l,trial[name])
                    self.assertLess(trial[name],h)

    def test_domain_and_price_joins(self):
        self.assertTrue(all(v["passed"] for v in self.data.values()))
        cold,w,full=(self.data[k] for k in ("cold","witness","cover"))
        for key in ("cold","witness","cover","gain","contrast","branch"):
            contiguous(self.data[key]["rows"],"delta",G.lo,G.hi)
        self.assertEqual(self.data["hot"]["beta"],["0","9/2"])
        self.assertEqual(self.data["far"]["beta"],["4.5","12"])
        self.assertEqual(self.data["far"]["x_min"],"0.1")
        self.assertLess(F(trace_bound()),F("1.736"))
        for k in range(len(LABELS)-1):
            for (l,a),(h,b) in zip(LEVELS,LEVELS[1:]):
                u=box(LABELS[k:k+2])
                hi=support(u,box([l,h]))
                self.assertGreaterEqual(F(hi,S),F(h)*b[k]/10**6)
                self.assertGreaterEqual(b[k],a[k])
                self.assertGreaterEqual(b[k],b[k+1])
        for x,y in zip(cold["rows"],w["rows"],strict=True):
            self.assertEqual(x["delta"],y["delta"])
            self.assertGreater(min(map(F,y["margins"])),0)
        for row in full["rows"]:
            contiguous(row["cells"],"T",TEMP.lo,TEMP.hi)
            for a in row["cells"]:
                t=box(a["T"])
                beta=t.inv()
                b=I(max(9*S//2,beta.lo),min(11*S,beta.hi))
                self.assertEqual(scaled(a["support"]),support(box(row["delta"]),b))
                self.assertGreaterEqual(box(a["v"]).lo,scaled(a["support"]))
                self.assertGreater(min(F(a[k]) for k in
                                   ("outside","gv","curvature","top","reserve")),0)
                if t.hi<=HEAT:
                    self.assertLess(box(a["Q"]).mag(),scaled(row["Qmin"]))
                else:
                    self.assertGreaterEqual(t.lo,HEAT)
                    self.assertGreater(box(a["Q"]).lo,-scaled(row["Qmin"]))
                if t.lo>=RIGHT:
                    self.assertLess(F(a["P_upper"]),F(row["P0min"]))
                else:
                    self.assertLessEqual(t.hi,RIGHT)

    def test_temperature_and_height_separation(self):
        q=self.data["contrast"]
        self.assertGreater(F(q["increase_fraction_ge"]),F(".001"))
        self.assertGreater(F(q["decrease_fraction_ge"]),F(".1"))
        self.assertEqual(F(q["gap_gt"]),F(".024"))
        for row in self.data["gain"]["rows"]:
            self.assertGreater(1000*F(row["P"][0]),1001*F(row["P0_upper"]))
        for s in q["rows"]:
            for label,l,r in (("pre",scaled(".14"),RIGHT),("early",HEAT,scaled(".164")),
                              ("optical",scaled(".164"),scaled(".196")),
                              ("late",scaled(".196"),TEMP.hi)):
                contiguous(s[label],"T",l,r)
                for c in s[label]:
                    if label in ("early","late"):
                        self.assertLess(box(c["Q"]).mag(),scaled(s["Qmin"]))
                    elif label=="optical":
                        self.assertLess(10*F(c["P"][1]),9*F(s["P0min"]))
                    else:
                        self.assertLess(F(c["P"][1]),F(s["P0min"]))

    def test_refined_heat_window(self):
        report=self.data["window"]
        self.assertEqual(report["T_Q_open"],["0.17","0.19"])
        self.assertEqual(F(report["gap_gt"]),F(".03"))
        for key,low,high in (("early",".164",".17"),("peak",".17",".19"),
                             ("late",".19",".196")):
            contiguous(report[key],"delta",G.lo,G.hi)
            for panel in report[key]:
                contiguous(panel["cells"],"T",scaled(low),scaled(high))
                for cell in panel["cells"]:
                    if key=="peak":
                        p=box(panel["P0"])
                        x=box(cell["P"])
                        self.assertGreater(10*x.lo,3*p.hi)
                        self.assertLess(20*x.hi,17*p.lo)
                    else:
                        self.assertLess(box(cell["Q"]).mag(),scaled(panel["Qmin"]))

    def test_pressure_response(self):
        b=self.data["branch"]
        self.assertGreater(F(b["growth"][0]),1)
        self.assertLess(F(b["growth"][1]),F("1.01"))
        for row in b["rows"]:
            contiguous(row["cells"],"T",scaled(".12"),scaled(".20"))
            for a in row["cells"]:
                self.assertGreater(F(a["x"][0]),F(b["x_gt"]))
                self.assertGreater(F(a["Q"][0]),F(b["Q_gt"]))


if __name__=="__main__":
    unittest.main()
