"""Pareto transport, threshold inversion and the close-to-one priority rule."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_crossing_strip_joint import (Family, surface, S_delta, entropy, partials,
                                        point, box, I, S, ONE, verified)
from ft_tc_crossing_strip_joint_tip import limiting
from ft_tc_crossing_strip_asymmetric import averages, rates, hashes
from ft_tc_crossing_strip_priority import bounds, constants
from ft_tc_crossing_strip_summary import workers, intersection

RUN = ROOT/"results"/"runs"/"2027-01-02-ft-tc-crossing"/"strip"


def read(name):
    return verified(RUN/(name+".json"))


class JointFront(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.family = Family(RUN)

    def test_prefix_averages_on_partial_bins(self):
        # At an arbitrary fraction of any bin the enclosure must cover both
        # exact averages of f(x)=1+x-3x^2 and x=0 must be harmless.
        n = 7
        f = lambda z: 1+z-3*z*z
        v = averages([f(I(i*S,(i+1)*S)/n) for i in range(n)])
        for i,(a,b) in enumerate(v):
            for j in range(9):
                u = (8*i+j)*ONE/(8*n)
                self.assertFalse((a-(1+u/2-u*u)).sign())
                self.assertFalse((b-(ONE/2+u/3-3*u*u/4)).sign())
        ones = averages([ONE]*11)
        self.assertTrue(all(a.lo==a.hi==2*b.lo==2*b.hi==S for a,b in ones))

    def test_mixed_temperature_derivatives_by_mean_value(self):
        for i,label,t in ((0,".39825",".137"),(2,".39982",".129"),(4,".40018",".126")):
            c,w = surface(self.family,point(label),i)
            temp = point(t)+I(-S//20000,S//20000)
            h = rates(c,w,partials(c,w,temp))
            def values(x):
                y = partials(c,w,x)
                return dict(K1=-y["Ptt"],m1=y["P_Td"],r1=y["St"]/entropy(y),
                            Z1=S_delta(y)/entropy(y))
            a,b = values(I(temp.lo)),values(I(temp.hi))
            for k in a:
                slope = (b[k]-a[k])/I(temp.hi-temp.lo)
                self.assertFalse((h[k]-slope).sign(),(label,k))

    def test_tangency_and_one_sided_limit(self):
        tip = read("fold/joint-tip")
        self.assertEqual(tip["limits"],limiting(read("fold/limit")))
        self.assertEqual(tip["limits"],read("joint")["limits"])
        for row in tip["cells"]:
            b = {k:box(v) for k,v in row["bounds"].items()}
            self.assertTrue(max(b[k].hi for k in ("C_d","T_d"))<0)
            for k in ("eta_T_excess","eta_g_excess","P_excess","Q_deficit"):
                self.assertGreater(b[k].lo,0)
        for group in read("joint")["covered"]:
            for row in group["cells"]:
                for key in ("C_joint","T_excess","g_excess","P_excess","Q_deficit"):
                    self.assertGreater(box(row["bounds"][key]).lo,0)

    def test_unequal_floors_and_transport_replay(self):
        data = read("summary")
        self.assertEqual(workers(RUN),data["workers"])
        self.assertEqual(read("asym/transport")["hashes"],hashes(RUN))
        x = data["transport"]
        self.assertEqual((x["slabs"],x["bins"]),(129,9628))
        h = box(x["bounds"]["H1"])
        self.assertTrue(-20*S<h.lo<=h.hi<-S)
        self.assertGreater(min(box(x["bounds"][k]).lo for k in ("K","H","A","B")),0)
        self.assertEqual(len(data["lower"]["join"]),16)
        self.assertEqual(len(data["fold_seam"]),12)
        self.assertRaises(ValueError,intersection,{"d":["0","1"]},{"d":["2","3"]})
        trade = read("trade")
        for row in trade["rows"].values():
            self.assertLess(box(row["left"]).hi,0)
            self.assertGreater(box(row["right"]).lo,0)
        for row in trade["comparisons"]:
            self.assertGreater(min(box(v).lo for v in row["gain"].values()),S)

    def test_joint_thresholds(self):
        data = read("design")
        first,second = [data["absolute"][k] for k in ("0.3985","0.3995")]
        self.assertEqual(first["limiting"],"P")
        self.assertEqual(second["limiting"],"Q")
        for case in (first,second):
            a = box(case["last"]["delta"])
            p,q = sorted([box(case[k]["delta"]) for k in ("joint_P","joint_Q")],
                         key=lambda x:x.lo)
            self.assertTrue(p.hi<a.lo<a.hi<q.lo)
        self.assertLess(box(first["best"]).hi,point(".90").lo)
        self.assertLess(box(second["best"]).hi,point(".925").lo)
        for key,row in data["relative"].items():
            self.assertEqual(box(row["values"]["relative"]).pair(),point(key).pair())
            self.assertEqual([box(y).sign() for y in row["oriented"]],[-1,1])

    def test_swapping_thresholds_up_to_the_fold(self):
        data = read("priority")
        self.assertEqual(data["estimates"],constants(read("fold/limit")))
        self.assertGreater(box(data["estimates"]["kappa"]).lo,2*S)
        self.assertGreater(box(data["lower_contrast"]).lo,box(data["max_squared_sum"]).hi)
        loss = read("fold/loss")
        rows = [bounds(r,loss) for r in read("fold/joint-tip")["cells"]
                if box(r["delta"]).lo>=box(data["delta"]).lo]
        self.assertEqual(rows,data["cells"])
        self.assertGreater(box(data["derivatives"]["net"]).lo,0)
        for k in ("P","Q"):
            a,b,c = [box(data["examples"][v]["values"][k]) for v in ("P","joint","Q")]
            self.assertTrue(a.hi<b.lo<=b.hi<c.lo)


if __name__=="__main__":
    unittest.main()
