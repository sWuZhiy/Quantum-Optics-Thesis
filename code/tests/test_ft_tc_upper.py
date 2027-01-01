"""Boundary, interpolation and rejection tests for the upper-branch report."""
from pathlib import Path
import sys
import unittest
import math
from copy import deepcopy

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_enclosure import I, S, scaled, ONE, ZERO
from ft_tc_global import P
from ft_tc_upper import (ALL, audit_partition, bounds_for, fields, partition,
                         rescale, axes)
from ft_tc_upper_interp import Tensor, build, gradients, weights
from ft_tc_rectangle_nodes import roots
from ft_tc_upper import jobs
from ft_tc_upper_join import verify_tiles


class UpperTests(unittest.TestCase):
    def test_periodic_dense_zero_field_and_pressure(self):
        from ft_tc_upper_ed import log_trace, zero_pressure, probe
        t, d = .257, .2
        u, v, w = math.exp((.2+d/2)/t), math.exp((.2-d/2)/t), math.exp(-.2/t)
        lam = (u+v+math.hypot(u-v,2*w))/2
        self.assertAlmostEqual(zero_pressure(t,d),math.log(lam),places=14)
        for n in (3,4,5):
            self.assertAlmostEqual(log_trace(n,t,d,0),math.log(lam**n+(u+v-lam)**n),places=12)
        result = probe(.26,.2,.47,.6)
        self.assertTrue(result["positive"])
        for row in result["sequence"]:
            self.assertLessEqual(row["lo"],row["hi"]+1e-12)

    def test_reject_corrupt_arm_proof(self):
        # Synthetic single-cell certificates exercise the structural replay.
        doc = dict(panel="arm",budget=bounds_for("arm"),topology=[],coverage=[])
        for kind,target,u,v in jobs("arm"):
            cell = dict(path="",s=u.pair(),t=v.pair(),bound=[str(target)]*2)
            doc["topology"].append(dict(quantity=kind,sign=target,s=u.pair(),t=v.pair(),
                                        cells=[cell]))
        lower = {k:"1" for k in ("trace","det","shift","W")}
        unit = dict(path="",s=ALL.pair(),t=ALL.pair(),a_lower=".21",
                    fields=[dict(x=["0","1"],schur=lower),dict(x=["1","1.45"],ring="1")])
        doc["coverage"].append(dict(key="field",s=ALL.pair(),t=ALL.pair(),
                                    error="1e-9",x_end="1.45",cells=[unit]))
        verify_tiles("arm",doc)
        for key,value in [("a_lower",".2"),("fields",unit["fields"][:1]),
                          ("fields",[dict(x=["0","1.45"],ring="1")])]:
            bad = deepcopy(doc)
            bad["coverage"][0]["cells"][0][key] = value
            with self.assertRaises(ArithmeticError):
                verify_tiles("arm",bad)
        lower["det"] = "0"
        with self.assertRaises(ArithmeticError):
            verify_tiles("arm",doc)

    def test_budgets_and_seams(self):
        for name in ("core","cap","arm"):
            budgets = bounds_for(name)
            self.assertIn("F_beta",budgets)
        b = rescale(I(scaled(".246")).inv(),*axes("cap")[:2])
        self.assertLessEqual(b.lo*123,143*S)
        self.assertGreaterEqual(b.hi*123,143*S)
        self.assertLess(b.hi,scaled("1.163"))
        with self.assertRaises(ArithmeticError):
            weights(32,-S,scaled("1.164"))

    def test_interpolated_tensor_with_extrapolation(self):
        # Known values on a rectangular rather than square grid.
        vals = [[a*a+3*b*b*b-a*b,ONE+2*a*b] for a in roots(4) for b in roots(8)]
        arr = build(vals,4,8,{"p":2})["p"]
        q = Tensor(arr,extra=True)
        for s in ("-1",".25","1.163"):
            x,y = I(scaled(s)),I(scaled("-.17"))
            for v,expected in zip(q.at(x,y),[x*x+3*y*y*y-x*y,ONE+2*x*y]):
                self.assertFalse((v-expected).sign())
                self.assertLess(v.hi-v.lo,10**43)
        data = gradients("cap",arr)
        x,y = I(scaled(".25")),I(scaled("-.17"))
        b0,b1,d0,d1 = axes("cap")
        expected = {"Fb":(2*x-y)*2/(b1-b0),"Fd":(9*y*y-x)*2/(d1-d0),
                    "Fdd":72*y/((d1-d0)*(d1-d0))}
        for key,target in expected.items():
            mat = [[[v] for v in row] for row in data[key]]
            self.assertFalse((Tensor(mat).at(x,y)[0]-target).sign())

    def test_partition_integrity(self):
        cells = partition(ALL,ALL,lambda a,b:{"ok":True} if max(a.hi-a.lo,b.hi-b.lo)<=S else None,1)
        self.assertEqual(len(cells),4)
        altered = deepcopy(cells)
        altered[0]["s"][1] = "0.01"
        for invalid in (cells[:-1],cells+cells[:1],altered):
            with self.assertRaises(ArithmeticError):
                audit_partition(invalid,ALL,ALL)

    def test_zero_cell_requires_schur(self):
        vals = {k:P([ONE,ZERO]) for k in ("W","shift","det","trace","ring")}
        self.assertIn("schur",fields(vals,S,1)[0])
        vals["det"] = P([ZERO,ONE])
        self.assertIsNone(fields(vals,S,1))
        self.assertIsNone(fields({k:P([ONE,ZERO]) for k in vals},S,S))
