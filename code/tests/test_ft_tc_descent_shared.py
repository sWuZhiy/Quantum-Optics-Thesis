"""Recheck the common-gain confidence calculation at unknown gain and median endpoints."""
import json
import itertools
from pathlib import Path
import math
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
import ft_tc_descent_shared as common


class CommonGainTests(unittest.TestCase):
    def test_independent_extrema_are_not_simultaneous(self):
        l,u=common.interval([[1.,1.],[1.,1.]],2,3,.01)
        self.assertAlmostEqual(l,.99**2)
        self.assertAlmostEqual(u,1.01**2)
        self.assertLess(3*.99**2-2*1.01**2,l)
        with self.assertRaises(ValueError):
            common.interval([[1.,1.],[1.,1.]],2,2,.001)

    def test_reconstruct(self):
        path=common.SAVED.with_name("shared.json")
        if not path.is_file():
            self.skipTest("large run outputs not present")
        a=json.loads(path.read_bytes())
        self.assertTrue(a["passed"])
        b=list(map(float,a["P0"]))
        count=0
        for r in a["trials"]:
            if not r["total"]:
                self.assertTrue(any(p["margin"]<=0 for p in r["pair"]))
                continue
            count+=1
            n,k,g=r["N"],r["K"],r["gain"]
            budget=0
            for p in r["pair"]:
                bounds=[]
                for j,test in enumerate(p["plan"]["measurements"]):
                    edges=[]
                    for q in test["tests"]:
                        side=q["sign"]
                        good,bad=q["good"],q["bad"]
                        self.assertGreater(good,bad)
                        fail=math.exp(test["shots"]*math.log1p(-(math.sqrt(good)-math.sqrt(bad))**2))
                        self.assertLessEqual(fail,.00125+1.e-12)
                        edge=(q["cut"]/(1+g*side))**2
                        edges.append(edge)
                        self.assertGreater(side*(edge-p["unscaled"][j][(side+1)//2]),0.)
                    bounds.append(edges)
                    budget+=test["shots"]
                for x,y,f,p0,P in itertools.product(*bounds,(1-g,1+g),b,map(float,p["thermal"])):
                    estimate=f**2*(k*y-n*x)/(k-n)-sum(b)/2
                    self.assertLess(abs(estimate-(P-p0)),r["relative"]*abs(P-p0))
            self.assertEqual(budget,r["total"])
        self.assertGreater(count,0)
