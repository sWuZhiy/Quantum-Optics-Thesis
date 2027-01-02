"""Recheck overlap, interval coverage and the source hashes of the field-tail tests."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_excess_outer_ring import (N, END, S, box, point, transfer,
    taylor_exp, ring, table, contiguous, budget)
from ft_tc_excess_outer_hot import curvature, digest, BRIDGE
from ft_tc_excess_outer_heat import upper
from ft_tc_excess_outer_extend import endpoint_factors
from ft_tc_review_witness import Fredholm, TRACES

ROOT = BRIDGE.parents[3]
RUN = ROOT/"results/runs/2027-01-02-ft-tc-excess/outer"


def read(name):
    return json.loads((RUN/(name+".json")).read_bytes())


class Outer(unittest.TestCase):
    def test_five_station_thermal_trace(self):
        label = "0.39"
        direct = Fredholm(TRACES,label,".125","strong",N,0)
        beta = point("8")
        co = ring(table(label),label,beta)
        exp = taylor_exp(N*beta*transfer(beta,point(label))[0],direct.order)
        for j in range(1,direct.order+1):
            self.assertEqual((exp[j]-co[j-1]-direct.z[N-1][0][j]).sign(),0)

    def test_chord_and_interpolation(self):
        self.assertLess(F(curvature()),144)
        self.assertEqual(upper(),5463)
        for s in [".5",".7","1"]:
            x,y = endpoint_factors(s)
            for u in [F(0),F(s)/2,F(1,2),F(1)]:
                self.assertEqual((1-u)*F(x.lo,S)+u*F(y.lo,S)-4*u*(1-u),(F(s)-2*u)**2)

    def test_far_gaps(self):
        for name,domain,x in [("ring395",["0.395","0.3975"],".03"),
                              ("ring390",["0.39","0.395"],".06")]:
            data = read(name)
            self.assertEqual((data["delta"],data["x_min"],data["T"]),(domain,x,[".06","1/6"]))
            for label,a in zip(domain,data["checks"],strict=True):
                self.assertEqual(a["label"],label)
                self.assertEqual(a["bounds"],budget(label)[1])
                contiguous(a["rows"],"s",-S,S)
                self.assertGreater(min(F(r["gap"]) for r in a["rows"]),0)
                rows = a["outer"]["rows"]
                contiguous(rows,"s",-S,S)
                for row in rows:
                    contiguous(row["cells"],"x",END.lo,point("1.6").hi)
                    self.assertGreater(min(F(c["gap"]) for c in row["cells"]),0)
        self.assertEqual(read("bridge")["T"],["1/6","3/16"])
        heat = read("heat")
        self.assertEqual(heat["delta"],["0.39","0.398"])
        self.assertGreater(box(heat["bridge_F"]).lo,0)

    def test_provenance(self):
        checked = {}
        for path in RUN.rglob("*.json"):
            doc = json.loads(path.read_bytes())
            self.assertTrue(doc["passed"])
            for file,h in doc["hashes"].items():
                if file not in checked:
                    checked[file] = digest(ROOT/file)
                self.assertEqual(checked[file],h,file)
        self.assertGreater(len(checked),40)
