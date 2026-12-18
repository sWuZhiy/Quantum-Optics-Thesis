import json
import math
from pathlib import Path
import sys
import unittest

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "src"))
import ft_tc_transfer_slice as ts


class TransferSliceTests(unittest.TestCase):
    def setUp(self):
        self.cfg = json.loads((BASE/"configs"/"ft-tc-transfer-slice.json").read_text())

    def test_moments(self):
        for spec in self.cfg["windows"].values():
            weights = ts.weights(**spec)
            for n in range(spec["degree"]+1):
                self.assertAlmostEqual(sum(w/m**(2*n) for m,w in weights.items()), float(n==0))
        with self.assertRaises(ValueError):
            ts.weights([4,4,5], 1)

    def test_integrable_limits(self):
        T = .25
        self.assertAlmostEqual(ts.tfim(T,-.2,0.), ts.classical_chain(T,-.2,0.))
        self.assertAlmostEqual(ts.tfim(T,0.,.3), ts.independent_spin(T,0.,.3))
        cfg = dict(self.cfg, windows={"main":{"M":[4,5,6,7,8], "degree":4}},
                   calibration_fields=[.1], calibration_abs_tol=[1e-8])
        rows = ts.calibrate(cfg, T, math.inf)
        self.assertLess(abs(rows[0]["error"]), 1e-12)
        self.assertLess(abs(rows[2]["error"]), 1e-8)

    def test_matched_baseline_and_aitken(self):
        chain = ts.Chain(self.cfg,.25,-.2,.2,math.inf)
        chain.raw = lambda h, M: 0.1*M + .25*h*h + h*h/M**2
        self.assertAlmostEqual(chain.delta_f(.2,"main"), .01)
        totals = [0.]
        for i in range(4):
            totals.append(totals[-1] - .3 + .2**i)
        result = ts.accelerate(totals)
        self.assertAlmostEqual(result["last"], -.3)
        self.assertAlmostEqual(result["previous"], -.3)
        with self.assertRaises(ArithmeticError):
            ts.accelerate([0.,1.,2.,3.,4.])

    def test_search_first_order(self):
        # f(h)-f(0)=-h^2*(1 + .1*h^2 - h^4); g_equal minimum at h^2=.05.
        class Model:
            cache = {}

            def delta_f(self,h,window):
                return -h*h*(1 + .1*h*h - h**4)
        g, scans = ts.search(self.cfg,self.cfg["cases"][0],Model(),.25)
        self.assertAlmostEqual(g,.25/math.sqrt(1.0025),places=9)
        cases = scans["fine"]["fixed_g"]
        self.assertGreater(cases[1]["branch"]["value"],0)
        self.assertEqual(cases[1]["best"]["h"],0)
        self.assertLess(cases[3]["best"]["value"],0)
        self.assertAlmostEqual(cases[2]["branch"]["h"],math.sqrt(.05),delta=1e-5)

    def test_search_continuous(self):
        class Model:
            cache = {}

            def delta_f(self,h,window):
                return -h*h*(1 - h*h)
        g, scans = ts.search(self.cfg,self.cfg["cases"][1],Model(),.25)
        self.assertEqual(scans["fine"]["onset"],g)
        cases = scans["fine"]["fixed_g"]
        self.assertEqual(cases[1]["best"]["h"],0)
        expected = math.sqrt((1-1/(16*cases[-1]["g"]**2))/2)
        self.assertAlmostEqual(cases[-1]["best"]["h"],expected,delta=1e-5)

    def test_resolution(self):
        values = dict(main=1.,short=1.,large=1.,last=1.,previous=.99)
        self.assertTrue(ts.diagnostics(self.cfg,values,0.,.001)["resolved"])
        self.assertFalse(ts.diagnostics(self.cfg,values,.11,.001)["resolved"])
        self.assertFalse(ts.diagnostics(self.cfg,dict(values,previous=.8),0.,.001)["resolved"])
