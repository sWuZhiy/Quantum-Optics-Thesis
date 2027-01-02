"""Checks of the infinite-chain excess, continuous peak order and readout window."""
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/src"))

from ft_tc_bridge_thermal import response
from ft_tc_enclosure import quartic_box
from ft_tc_excess_near import (Anchored, Surface, Slope, BAND, I, box, point,
                               verified, pair)
from ft_tc_excess_mid import required, WIN, COLD, leaf
from ft_tc_excess_cold import cell as cold_check
from ft_tc_excess_optimum import BASE, Narrow, peaks, protocol
from ft_tc_excess_drift import hull
from ft_tc_excess_window import WINDOW, KEEP, check, control
from ft_tc_excess_lower import Lower, check_station, SPAN, SPLIT
from ft_tc_excess_cool import Cool, verify
from ft_tc_excess_warm import constraints
from ft_tc_rectangle import contiguous


class ExcessNear(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.docs = {k: verified(BASE / "near" / (k+".json"))
                    for k in ("mid", "cold", "optimum", "drift", "window",
                              "lower", "cool", "warm")}
        cls.family = Anchored()
        cls.anchors = {F(r["delta"]): r for r in cls.docs["optimum"]["rows"]}

    def test_spin_response_and_flip_kernel(self):
        # These coefficients and derivatives come from the classical Gibbs measure
        # and explicit flip paths, independently of the finite-ring series.
        cases = ((Cool, ".395", (".0625", ".105")),
                 (Lower, ".395", (".105", ".125", ".166")),
                 (Surface, ".397993", (".06", ".125", ".166")),
                 (Narrow, ".397993", (".1342", ".1475")))
        for cls, label, temperatures in cases:
            d = point(label)
            chart = cls(self.family, d)
            for name in temperatures:
                t = point(name)
                s = chart.at(t)
                r = response(t, d)
                f = quartic_box(t, d, "beta")
                beta = t.inv()
                ft = -f.d*beta*beta
                ftt = (f.dd*beta+2*f.d)*beta*beta*beta
                for k, target in enumerate(((-r.v, -r.d, -r.dd), (f.v, ft, ftt))):
                    for v, ref in zip(s.a[k][:3], target, strict=True):
                        self.assertEqual((v-ref).sign(), 0, (cls, name, k))
        d, t = point(".397993"), point(".125")
        derivative = Slope(self.family, d).at(t).a[1][0]
        self.assertFalse((derivative-quartic_box(t, d).d).sign())
        # Warm interpolation uses a different beta grid. Check the stored enclosures
        # at both ends without rebuilding all high-order trace moments here.
        warm = self.docs["warm"]
        self.assertEqual(warm["disks"], constraints())
        for i in (0, -1):
            row = warm["rows"][0]["cells"][i]
            direct = quartic_box(point(row["T"][i]), point(".395")).v
            self.assertFalse((box(row["F"])-direct).sign())

    def test_full_temperature_seams(self):
        for item in self.docs.values():
            self.assertTrue(item["passed"])
        cold, middle = self.docs["cold"], self.docs["mid"]
        far = verified(BASE / "outer/far.json")
        hot = verified(BASE / "outer/hot.json")
        self.assertTrue(far["passed"] and hot["passed"])
        for doc in (cold, middle, far, hot):
            self.assertEqual(doc["delta"], BAND.pair())
        self.assertEqual(cold["T"], ["0", "0.06"])
        self.assertEqual(middle["T"][0], cold["T"][1])
        self.assertEqual(box(far["T"]).pair(), middle["T"])
        self.assertEqual(middle["max_x"], far["x_min"])
        self.assertEqual(F(middle["T"][1]), F(hot["bridge"]["T"][0]))
        self.assertEqual(F(hot["bridge"]["T"][1])*F(hot["hot_beta"][1]), 1)
        self.assertEqual(F(hot["hot_beta"][0]), 0)
        contiguous(cold["cells"], "delta", BAND.lo, BAND.hi)
        for entry in cold["cells"]:
            self.assertGreater(min(map(F, entry["margins"].values())), 0)
            self.assertGreater(F(entry["gain_min"]), 0)
        first = cold["cells"][0]
        self.assertEqual(cold_check(self.family, *map(F, first["delta"])), first)

    def test_peak_derivative_signs(self):
        doc = self.docs["mid"]
        contiguous(doc["rows"], "delta", BAND.lo, BAND.hi)
        for row in doc["rows"]:
            cells = row["cells"]
            t = box(doc["T"])
            contiguous(cells, "T", t.lo, t.hi)
            self.assertGreater(F(row["lower_P_rise"]), 0)
            for z in cells:
                self.assertLess(max(F(z[k][1]) for k in ("Rxx", "Rx_upper")), 0)
                if F(z["F"][0]) > 0:
                    continue
                self.assertGreater(min(F(z[k][0]) for k in ("Rt", "St")), 0)
                t = box(z["T"])
                for key, peak in WIN.items():
                    if key == "P" and t.hi <= COLD:
                        continue
                    if t.hi <= peak.lo:
                        self.assertGreater(F(z[key+"t"][0]), 0)
                    elif t.lo >= peak.hi:
                        self.assertLess(F(z[key+"t"][1]), 0)
                    else:
                        self.assertTrue(peak.lo <= t.lo < t.hi <= peak.hi)
                        self.assertLess(F(z[key+"tt"][1]), 0)
            sample = cells[len(cells)//2]
            t = box(sample["T"])
            new, err = leaf(Surface(self.family, box(row["delta"])), t.lo, t.hi)
            self.assertIsNone(err)
            self.assertEqual(pair(new), sample)
        self.assertRaises(ArithmeticError, required, "P", WIN["P"].lo-1, WIN["P"].hi)

    def test_excess_sign_and_counterexample(self):
        # Solve the same balance at the two sign witnesses. Check the order of
        # temperatures and the sign again via the plateau crossing, without a ratio.
        for name, sign in ((".397992", -1), (".397993", 1)):
            record = self.anchors[F(name)]
            c, z = peaks(self.family, point(name))
            p0 = box(record["P0"])
            values = protocol(c, z, p0)
            for key, value in {**z, **values}.items():
                self.assertEqual(value.pair(), record[key])
            self.assertEqual((z["P_j"]-p0).sign(), sign)
            self.assertEqual((values["T_plateau"]-z["T_j"]).sign(), sign)
            self.assertEqual((values["weight"]-1).sign(), sign)
            self.assertLess(values["T_thermal"].hi, z["T_j"].lo)
            self.assertFalse((z["Q_j"]*z["P_max"]-z["P_j"]*z["Q_max"]).sign())
            self.assertRaises(ArithmeticError, protocol, c, z, z["P_max"])

    def test_continuous_crossing(self):
        dd = self.docs["drift"]
        contiguous(dd["cells"], "delta", BAND.lo, BAND.hi)
        for key, side in (("dExcess", 1), ("dGap", -1)):
            values = hull([box(v[key]) for v in dd["cells"]])
            self.assertEqual(values.pair(), dd["bounds"][key])
            self.assertEqual(values.sign(), side)
        z = dd["crossing"]
        root = box(z["delta"])
        self.assertTrue(point(".397992").hi < root.lo < root.hi < point(".397993").lo)
        self.assertLess(root.hi-root.lo, point("4e-9").lo)
        x = point(".397993")
        y = box(self.anchors[F(".397993")]["excess"])
        for check_row in z["checks"]:
            region = box(check_row["delta"])
            self.assertTrue(region.lo <= root.lo and region.hi >= x.hi)
            slope = box(check_row["dExcess"])
            self.assertGreater(slope.lo, 0)
            estimate = x-y/slope
            self.assertTrue(estimate.lo <= root.lo and root.hi <= estimate.hi)
        self.assertEqual(z["checks"][-1]["enclosure"], z["delta"])

    def test_common_window(self):
        win = self.docs["window"]
        self.assertEqual(win["window"], ["0.1342", "0.1346"])
        self.assertEqual(F(win["keep"]), F(13, 20))
        contiguous(win["cells"], "delta", BAND.lo, BAND.hi)
        contiguous(win["subsets"], "delta", BAND.lo, BAND.hi)
        left = self.anchors[F(".3975")]
        for label, stamp in ((".3975", left), (".398", self.anchors[F(".398")])):
            c = Narrow(self.family, point(label))
            a, b = [c.arc(I(t)) for t in (WINDOW.lo, WINDOW.hi)]
            p = (b["P"]-box(stamp["P0"]))/box(stamp["thermal_peak"])
            q = a["Q"]/box(stamp["Q_max"])
            self.assertGreater(min(p.lo, q.lo), KEEP.hi)
            if stamp is left:
                self.assertEqual(p.pair(), win["left_warm_A"])
                self.assertEqual(q.pair(), win["left_cold_B"])
        for entry in win["cells"]:
            for k in ("dP_margin", "dQ_margin", "dK", "Qt"):
                self.assertGreater(F(entry[k][0]), 0)
            self.assertLess(F(entry["Pt"][1]), 0)
        self.assertEqual(control(win["cells"], left), win["extra"])
        src = self.docs["drift"]["cells"][0]
        self.assertEqual(check(self.family, src, win["subsets"][0]), win["cells"][0])
        self.assertRaises(ArithmeticError, check, self.family, src, win["subsets"][-1])
        fake = dict(win["cells"][0], dQ_margin=["-1", "1"])
        self.assertRaises(ArithmeticError, control, [fake], left)

    def test_lower_temperature_support(self):
        docs = [self.docs[k] for k in ("cool", "lower", "warm")]
        self.assertEqual(SPAN.hi, BAND.lo)
        contiguous(docs, "T", point(".0625").lo, point(".175").hi)
        for doc in docs:
            contiguous(doc["rows"], "delta", SPAN.lo, SPAN.hi)
            self.assertEqual(doc["x_max"], "0.03")
        for cold, anchor, warm in zip(*(d["rows"] for d in docs), strict=True):
            p, q = box(anchor["P"]["P"]), box(anchor["Q"]["Q"])
            self.assertLessEqual(F(anchor["P_before"]), F(".14"))
            self.assertGreaterEqual(F(anchor["Q_after"]), F(".14"))
            for r, doc in zip((cold, anchor, warm), docs, strict=True):
                self.assertEqual(r["delta"], anchor["delta"])
                span = box(doc["T"])
                contiguous(r["cells"], "T", span.lo, span.hi)
                for v in r["cells"]:
                    self.assertLess(box(v["Rxx"]).hi, 0)
                    if "caps" in v:
                        self.assertLess(max(map(F, v["caps"].values())), 0)
                    else:
                        self.assertLess(box(v["rx_cap"]).hi, 0)
                    t = box(v["T"])
                    if r is not anchor or t.lo >= SPLIT.lo:
                        self.assertLess(box(v["P"]).hi, p.lo)
                    if r is not anchor or t.hi <= SPLIT.hi:
                        self.assertLess(box(v["Q"]).hi, q.lo)
        r = docs[1]["rows"][0]
        d = box(r["delta"])
        domain = Lower(self.family, d)
        self.assertEqual(pair(check_station(domain, point(".125"))), r["P"])
        c = Cool(self.family, d)
        trial = docs[0]["rows"][0]["cells"][0]
        self.assertEqual(verify(c, box(trial["T"]), box(r["P"]["P"]), box(r["Q"]["Q"])), trial)
        self.assertRaises(ArithmeticError, domain.at, point(".167"))
        self.assertRaises(ArithmeticError, c.at, point(".10501"))
        self.assertRaises(ArithmeticError, Surface, self.family, point(".395"))
        self.assertRaises(ArithmeticError, Lower, self.family, point(".394999"))
