"""Recheck signs at the two sides of the narrow predicted peaks and sample budgets."""
from decimal import Decimal as D, localcontext
from pathlib import Path
import json
import math
import unittest

DATA = Path(__file__).resolve().parents[2]/"results/runs/2027-01-02-ft-tc-descent"


def read(name):
    return json.loads((DATA/(name+".json")).read_bytes())


def scaled(row):
    p = row["ground_and_band"]
    g,x,dx,k,G = [D(str(p[t])) for t in ["gap","x","dx","kappa","delta"]]
    C = 1-k
    G += D(".8")
    weights = [D(str(v)) for v in p["weights"]]
    levels = []
    for z in zip(*p["values"],strict=True):
        a,b,c,d,e = [D(str(y)) for y in z]
        levels.append((a,-x*(8*(b-c)-d+e)/(12*dx)))
    def total(t):
        f = C*t*((g-G)/t).exp()
        h = f*(G+t)
        for w,(a,b) in zip(weights,levels,strict=True):
            y = w*((g-a)/t).exp()
            f += y*(b-C*t)
            h += y*(a*(b-C*t)-C*t*t)
        return f,h
    return total


class Evidence(unittest.TestCase):
    def test_dispersion_peak_and_return(self):
        with localcontext() as ctx:
            ctx.prec = 48
            for v in read("tangent/dispersion")["rows"]:
                if v["prediction"]["D"]!=12:
                    continue
                tp,tr = [D(str(v["prediction"][k])) for k in ("tp","tr")]
                side = (tr-tp)/4
                f = scaled(v)
                self.assertGreater(f(tp-side)[1],0)
                self.assertLess(f(tp+side)[1],0)
                self.assertGreater(f(tr-side)[0],0)
                self.assertLess(f(tr+side)[0],0)

    def test_joint_amplitude_targets(self):
        z = read("accuracy/pairs")
        self.assertEqual(z["P0"],read("vote/detail")["cold"]["P0"])
        self.assertLessEqual(8*z["one_sided"],.01)
        for record in z["trials"]:
            n,k = record["N"],record["K"]
            for i,total in enumerate(record["total"]):
                if total is None:
                    continue
                cost = 0
                for p in record["pair"]:
                    t = p["levels"][i]
                    tests = t["plan"]["measurements"]
                    width = (n*tests[0]["radius"]+k*tests[1]["radius"])/(k-n)
                    for test in tests:
                        for event in test["tests"]:
                            delta = (math.sqrt(event["good"])-math.sqrt(event["bad"]))**2
                            self.assertLessEqual(test["shots"]*math.log1p(-delta),
                                                 math.log(z["one_sided"])+1e-11)
                        cost += test["shots"]
                    for ref in map(float,z["P0"]):
                        for y in map(float,p["thermal"]):
                            for s,m in zip((-1,1),p["measured"],strict=True):
                                err = abs(m+s*width-p["midpoint"]-(y-ref))
                                self.assertLess(err,t["relative"]*abs(y-ref))
                self.assertEqual(cost,total)

    def test_external_temperature(self):
        a = read("vote/votes")
        control = a["negative_control"]
        test = a["cases"][control["device"]]
        self.assertEqual(test["shots"],[control["equal_budget"]]*2)
        self.assertLess(float(test["joint_error"]),.01)
        self.assertLess(float(control["failure"][-1]),.00011)
        bound = control["evidence"]
        self.assertGreater(D(bound["l"])-D(test["rho"])*D(bound["u"]),D(".01863"))


if __name__=="__main__":
    unittest.main()
