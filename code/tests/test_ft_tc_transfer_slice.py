import json
from decimal import Decimal, localcontext
import math
from pathlib import Path
import sys
import unittest

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "src"))
import ft_tc_transfer_slice as ts
import ft_tc_transfer_precision as prec
from ft_tc_transfer_report import sextic_diagnostic, replay_minima
from ft_tc_transfer_anchors import summarize_case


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

    def test_precision_targets(self):
        cfg = json.loads((BASE/"configs"/"ft-tc-transfer-near.json").read_text())
        for case in cfg["cases"]:
            self.assertTrue(set(case["probes"]).issubset(case["offsets"]))
            for s in [-1, 1]:
                self.assertIn(cfg["plot"]["offset"]*s, case["offsets"])
        point = {"offset":0, "candidates":[{"h":0.,"value":0.}]}
        fine = {"fixed_g":[point], "equal":{"best":{"h":.1}}}
        data = {"scans":{"fine":fine}, "probes":[{"offset":.01,"h":.03},
                {"offset":-.01,"h":.02},{"offset":.005,"unresolved":"missing branch"}]}
        a,b = cfg["cases"]
        self.assertEqual(prec.precision_fields(data,a,.004),
                         [("coexistence",.1,0),("flank",.03,.01),("flank",.02,-.01)])
        self.assertEqual(prec.precision_fields(data,b,.004),[("subfloor",.001,0),("floor",.004,0)])
        point["candidates"].append({"h":.0001,"value":1e-14})
        data["probes"].pop()
        self.assertEqual(prec.precision_fields(data,b,.004),
                         [("micro",.0001,0),("floor",.004,0),("nearest_positive",.03,.01)])

    def test_sextic_checks(self):
        cfg = json.loads((BASE/"configs"/"ft-tc-transfer-star.json").read_text())
        case = cfg["cases"][1]
        class Model:
            cache = {}

            def delta_f(self,h,window):
                return -h*h + h**6
        g, scans = ts.search(cfg,case,Model(),.25)
        self.assertEqual(scans["fine"]["equal"]["grid"][0],case["equality_floor"])
        self.assertIn(.003,scans["fine"]["fixed_g"][0]["grid"])
        scan = dict(T=case["T"],g_local=g,coefficients={"a6":1.},scans=scans,
                    probes=[dict(h=.04,offset=.0000002)])
        fields = prec.precision_fields(scan,case,cfg["h_floor"])
        rows = [dict(label=label,h=str(h),offset=str(off),
                     D={key:str(Decimal(str(h))**6) for key in ("5-11","6-12","5-12")})
                for label,h,off in fields]
        check = dict(T=case["T"],center=g,results=rows)
        self.assertTrue(sextic_diagnostic(case,scan,check)["interval_passed"])
        rows[0]["D"]["5-11"] = "-1e-16"  # Outside the predeclared interval.
        self.assertTrue(sextic_diagnostic(case,scan,check)["interval_passed"])
        rows[1]["D"]["5-11"] = "-1e-16"
        self.assertFalse(sextic_diagnostic(case,scan,check)["interval_passed"])

    def test_summary_requires_measured_signs(self):
        positive = {"offset":1e-6,"tracks":{"fine":{"phi":.01}},
                    "D":{"values":{"main":-1e-9},"ratio":80.,"resolved":True}}
        data = {"T":.26,"center":.5,"g_local":.5,
                "coefficients":{"a4":.001,"a6":.03}, "probes":[positive],
                "scans":{"fine":{"equal":{"best":{"value":.5001}}, "fixed_g":[
                    {"offset":0.,"best":{"value":-1e-15}},
                    {"offset":1e-6,"branch":{"value":-1e-9}}]}}}
        case = {"center":"local","probes":[1e-6]}
        row, probes = summarize_case(case,data,{},self.cfg)
        self.assertEqual(row["type"],"continuous")
        self.assertIsNone(row["jump_if_resolved"])
        self.assertEqual(probes,[(1e-6,.01)])
        data["scans"]["fine"]["fixed_g"][0]["best"]["value"]=-1e-7
        with self.assertRaises(ValueError):
            summarize_case(case,data,{},self.cfg)
        data["scans"]["fine"]["fixed_g"][0]["best"]["value"]=0.
        positive["D"]["resolved"]=False
        with self.assertRaises(ValueError):
            summarize_case(case,data,{},self.cfg)

    def test_grid_replay(self):
        def archive(value):
            p = {"h":.012, "value":.488001, "kind":"endpoint"}
            eq = {"grid":[.012,.01202,.1], "values":[.488001,value,.49],
                  "best":p, "candidates":[p]}
            return {"T":.257,"g_local":.488, "scans":{"fine":{
                "equal":eq, "onset":.488, "fixed_g":[]}}}
        data = archive(.4880009)
        changes = replay_minima(data,1e-12)
        self.assertEqual(changes[0]["after"]["kind"],"sample")
        self.assertEqual(changes[0]["after"]["h"],.01202)
        self.assertEqual(replay_minima(data,1e-12),[])
        with self.assertRaises(ValueError):
            replay_minima(archive(.48799),1e-12)

    def test_decimal_extrapolation(self):
        with localcontext() as ctx:
            ctx.prec = 45
            data = {m: 1 + Decimal(2)/m**2 - Decimal(3)/m**4 for m in range(5,13)}
            self.assertLess(abs(prec.intercept(data)-1), Decimal("1e-39"))

    def test_decimal_transfer(self):
        with localcontext() as ctx:
            ctx.prec = 45
            T,J,d,h = map(Decimal, ["0.265","-0.2","0.2","0.03"])
            f0, _ = prec.decimal_f(T,J,d,Decimal(0),5)
            x = (-J/T).exp()
            a, b = x*(d/(2*T)).exp(), x*(-d/(2*T)).exp()
            lam = (a+b+((a-b)**2+4/x**2).sqrt())/2
            self.assertLess(abs(f0 + T*lam.ln()), Decimal("1e-37"))
            f, _ = prec.decimal_f(T,J,d,h,5)
            ref = ts.free_energy(.265,-.2,.2,.03,5)
            self.assertAlmostEqual(float(f),ref["f"],places=14)
