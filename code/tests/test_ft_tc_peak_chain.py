"""Peak geometry, environment decomposition and conditional sensitivity checks."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))

from ft_tc_enclosure import I, scaled, ONE
from ft_tc_peak_audit import environment, tiles, pair
from ft_tc_peak_band import Surface, point, box, newton, arc, D
from ft_tc_peak_signal import barrier, protocol, UNIT_K
from ft_tc_peak_contrast import section, coefficients
from ft_tc_peak_chart import OLD
from ft_tc_upper_join import verified

FOLDER = ROOT/"results/runs/2027-01-01-ft-tc-peaks"


class PeakChainTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.surf = Surface(FOLDER/"chart.json")
        cls.audit = verified(FOLDER/"audit.json")
        cls.signal = verified(FOLDER/"signal.json")
        cls.contrast = verified(FOLDER/"contrast.json")

    def test_newton_reproduces_degree_eight(self):
        nodes = [ONE*i/4 for i in range(-4,5)]
        def p(u):
            return u*u*u*u*u*u*u*u-3*u+2
        z = point(".123")
        val,grad = newton([p(v) for v in nodes],z)
        self.assertFalse((val-p(z)).sign())
        self.assertFalse((grad*point(".00001")-(8*z*z*z*z*z*z*z-3)).sign())

    def test_environment_balance(self):
        t,d = point(".1256"),point(".40025")
        p,values = environment(t,d)
        self.assertGreater(p[0]["p"].lo,scaled(".999"))
        self.assertGreater(p[1]["k"].lo,(2*p[0]["k"]).hi)
        self.assertLess(values["local"].hi,0)
        self.assertGreater(values["weight"].lo,0)
        self.assertFalse((values["weight"]+values["local"]-values["alpha_t"]).sign())
        self.assertFalse((values["weight2"]+values["local2"]+values["cross"]-
                          values["alpha_tt"]).sign())

    def test_domain(self):
        with self.assertRaises(ArithmeticError):
            self.surf.section(point(".125"),point(".39"))
        with self.assertRaises(ArithmeticError):
            self.surf.section(point(".15"),D)
        with self.assertRaises(ArithmeticError):
            arc(self.surf,point(".1256"),point(".40026"))

    def test_derivatives_against_centered_differences(self):
        t,d = point(".126"),point(".400246")
        v = arc(self.surf,t,d)
        for key,dt,dz in (("t",point("1e-6"),I(0)),("z",I(0),point("1e-7"))):
            a,b = [arc(self.surf,t+i*dt,d+i*dz) for i in (-1,1)]
            for name in ("Pt","Qt"):
                # Diagnostic only. In particular the differencing check never
                # enters the interval proof of the mixed derivatives.
                value = (b[name]-a[name])/(2*(dt+dz))
                self.assertLess((value/v[name+key]-1).mag(),scaled(".04"))

    def test_entire_band(self):
        self.assertEqual(tiles(self.surf),self.audit["tiles"])
        drift = box(self.audit["drifts"]["delta_g_per_e"])
        self.assertGreater(drift.lo,scaled(".098"))
        self.assertLess(drift.hi,scaled(".142"))
        for r in self.audit["tiles"]:
            if "St" in r:
                self.assertGreater(box(r["St_direct"]).lo,0)
                for k in ("P","Q"):
                    if not box(r[k+"t"]).sign():
                        self.assertLess(box(r[k+"tt"]).hi,0)

    def test_barrier_and_units(self):
        self.assertTrue(scaled(".403")<UNIT_K.lo<=UNIT_K.hi<scaled(".404"))
        for k in ("P","Q"):
            p = {i:box(q) for i,q in self.audit["peaks"]["primary"][k].items()}
            metrics = barrier(self.surf,p)
            self.assertEqual(pair(metrics),self.signal["barrier_"+k])
            self.assertGreater(metrics["N_thermal"].lo,scaled("8e14"))
            self.assertLess(metrics["N_thermal"].hi,scaled("1e15"))
            self.assertFalse((metrics["height"]*metrics["N_thermal"]-p["T"]).sign())
        self.assertGreater(self.signal["width_gain"],500)

    def test_two_settings(self):
        results = protocol(self.surf)
        self.assertEqual(results,self.signal["protocol"])
        left,right = results["Q_station"],results["P_station"]
        self.assertLess(box(left["measured_P"]).hi,box(right["measured_P"]).lo)
        self.assertGreater(box(left["indirect_Q"]).lo,box(right["indirect_Q"]).hi)

    def test_contrast_and_barrier(self):
        fold = verified(OLD/"fold.json")
        limit = coefficients(fold,verified(OLD/"report.json"))
        self.assertEqual(pair(limit),self.contrast["limits"])
        replay = section(self.surf,box(fold["limits"]["t"]),fold["sections"][1],limit)
        self.assertEqual(replay,self.contrast["rows"][1])
        for r in self.contrast["rows"]:
            for k in ("P","Q"):
                for suffix in ("_loss_ratio","_barrier_ratio"):
                    self.assertLess((box(r[k+suffix])-1).mag(),scaled(".006"))


if __name__=="__main__":
    unittest.main()
