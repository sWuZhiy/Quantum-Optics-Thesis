"""Small independent checks of the finite-size estimators and enclosures."""
import itertools
import json
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/src"))
from ft_tc_scaleup_rings import blocks, spectrum, thermo
from ft_tc_scaleup_mix import Mixture, curve, Table, Wider
from ft_tc_scaleup_exclude import score_extreme, point, box, S, ZERO, ONE
from ft_tc_scaleup_pressure import positive, shift, evaluate
from ft_tc_scaleup_joint import compare, shot
from ft_tc_scaleup_limit import adaptive, measure, rules, density, obs
from ft_tc_scaleup_axes import arc, therm

RUN = ROOT / "results/runs/2027-01-01-ft-tc-scaleup"


def data(name):
    return json.loads((RUN / (name + ".json")).read_bytes())


class ThermalTests(unittest.TestCase):
    def test_complete_spin_spectrum(self):
        for L in (5, 6):
            h, d, t = .271, .35, .14
            H = np.zeros((2**L, 2**L))
            for i in range(len(H)):
                bits = [(i >> j) & 1 for j in range(L)]
                H[i, i] = d*bits.count(0) + .4*sum(x != bits[j-1] for j, x in enumerate(bits))
                for j in range(L):
                    H[i, i ^ (1 << j)] = h / 2
            vals = np.linalg.eigvalsh(H)
            E, _ = spectrum(L, blocks(L, d), h)
            np.testing.assert_allclose(sorted(E), vals, atol=5e-14, rtol=0)
            free, u, c, cp = thermo(L, E, t)
            self.assertAlmostEqual(free, -t*np.log(np.exp(-vals/t).sum())/L, 13)
            step = 1e-6
            diff = (thermo(L, vals, t+step)-thermo(L, vals, t-step))/(2*step)
            np.testing.assert_allclose(diff[:3], [(free-u)/t, c, cp], atol=3e-9)

    def test_weak_window(self):
        rings = data("thermal/rings")
        tag = "joint"
        label = "0.3985"
        s = rings["settings"][label][tag]
        f = curve(rings["cases"][label][-1], tag)[0]
        dyn = data("dyn/dynamic")["cases"][label][tag]
        m = Mixture(s, f, dyn, k=48)
        w = data("thermal/mixture")["cases"][label][tag]["windows"]["original"]
        N = w["threshold"]["N"]
        self.assertAlmostEqual(m.threshold(w["tau"])["N"]/N, 1., 8)
        ev = m.estimator(w["tau"])
        self.assertTrue(min(ev(.98*N)[0]) < .95 < min(ev(1.02*N)[0]))
        self.assertLess(data("thermal/exclude")["min_N"], N)
        # Separate quadrature for the zero-mode-only average.
        a = Mixture(s, f)
        dt = w["tau"]
        def integrand(v, power):
            x = v*v*s["x"]
            d = a.fields([p(x) for p in f], dt)[0]
            return np.exp(-N*d/(a.t+dt))*v**power
        def integral(power):
            return quad(integrand, 0., 1.54, args=(power,), points=[.1,.8,1.,1.1],
                        epsabs=1.e-10, epsrel=1.e-10)[0]
        p = a.average(a.prepare(dt), N)[0]
        self.assertAlmostEqual(p, a.m*s["x"]*integral(2)/integral(0)-(a.t+dt)/(2*N), 12)

    def test_strong_window(self):
        tag = "joint"
        row = data("thermal/wide")["cases"]["0.3"][-1]
        tab = Table(row, tag)
        m = Wider(tab, data("dyn/extension")["cases"]["0.3"][tag])
        self.assertLess(max(tab.errors), 1e-10)
        out = m.threshold(.0004)
        ref = data("thermal/corrected")["cases"]["0.3"][tag]["window4"]
        self.assertAlmostEqual(out["N"]/ref["N"], 1., 6)
        np.testing.assert_allclose(m.infinite(.0004), ref["inf"])
        with self.assertRaises(ArithmeticError):
            tab.slice(.1*m.t, tab.dm)

    def test_ratio_extrema(self):
        cells = [(point(y), box(z)) for y,z in
                 [(".1", ["1", "3"]),(".4", ["2", "5"]),(".7", ["4", "9"])]]
        tail = point(".002")
        for up in (True, False):
            all_values = []
            for weights in itertools.product(*[(w.lo, w.hi) for _,w in cells]):
                num = sum(y.lo*t for (y,_),t in zip(cells, weights))
                num += (1 if up else -1)*tail.hi*S
                all_values.append(-(-num//sum(weights)) if up else num//sum(weights))
            self.assertEqual(score_extreme(cells, tail, up).lo, (max if up else min)(all_values))
        z = data("thermal/exclude")
        i = z["panels"][0]["first"]
        for panel in z["panels"]:
            self.assertEqual(panel["first"], i)
            self.assertLess(float(panel["contrast_max"]), .95)
            i = panel["last"]+1
        self.assertEqual(i, z["min_N"])

    def test_polynomial_interval(self):
        co = [point(".2501"), -ONE, ONE]
        self.assertGreater(positive(co, ZERO, ONE), 1)
        self.assertEqual(evaluate(shift(co, point(".4")), point(".2")).lo,
                         evaluate(co, point(".6")).lo)
        with self.assertRaises(ArithmeticError):
            positive([point(".249999"), -ONE, ONE], ZERO, ONE)

    def test_proof_steps(self):
        z = data("thermal/finite")
        for row in z["cases"]:
            for proof, fn in [(row["means"], lambda n: compare(z["reference"], row, n)),
                              (row["shots"][0], lambda n: shot(z["reference"], row, n, 1))]:
                n = proof["N"]
                self.assertEqual(proof, fn(n))
                self.assertTrue(fn(2*n)["passed"])
                prev = fn(n-100000)
                self.assertFalse(prev and prev["passed"])

    def test_size_limit(self):
        for k in (None, 1.3):
            r = .007
            np.testing.assert_allclose(adaptive(150, r, k), measure(rules(42), 150, r, k),
                                       rtol=0., atol=2e-10)
            q = .8
            step = 1.e-6
            response = (density(q, r-step, k)-density(q, r+step, k))/(2*step)
            self.assertAlmostEqual(response/(1 if k is None else 2*k), obs(q*q, r, k), 9)

    def test_other_axes(self):
        for h in (.3, .9):
            t, step, n = .15, 1.e-5, 256
            a = arc(h, t, n, True)
            self.assertGreater(a["M"], therm(h, t, n)[2])
            slope = (arc(h, t+step, n)["M"]-arc(h, t-step, n)["M"])/(2*step)
            self.assertAlmostEqual(a["Q"], t*slope*a["P"]/a["M"], 8)

    def test_two_peak_budget(self):
        from ft_tc_scaleup_calibration import stress
        from ft_tc_scaleup_pair import plan
        for label, rec in data("thermal/pair")["cases"].items():
            self.assertEqual(rec["common"], max(v["plan"]["threshold"]["N"]
                                                for v in rec["stations"].values()))
            self.assertGreater(data("thermal/screen")["cases"][label]["range"][0], rec["eps"])
        ref = data("thermal/pair")["cases"]["0.39"]
        for tag, row in ref["stations"].items():
            m = Wider(Table(row["thermal"][-1],tag),row["mode"])
            u = plan(m,ref["eps"])
            self.assertAlmostEqual(u["tau"]/row["plan"]["tau"],1.,8)
            got = stress(m,u["tau"],ref["eps"],ref["common"])
            prev = data("thermal/calibration")["cases"]["0.39"][tag]
            self.assertEqual([v["passed"] for v in got["tested"]],[v["passed"] for v in prev["tested"]])
            self.assertTrue(all(got["tested"][3]["passed"][2:]))
