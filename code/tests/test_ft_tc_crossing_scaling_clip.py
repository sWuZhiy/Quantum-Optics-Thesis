"""Fixed-cap kurtosis and deconvolution from the same unsigned histogram."""
from fractions import Fraction
from math import cos,sqrt
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_crossing_fredholm import S,pt,ONE
from ft_tc_crossing_scaling_clip import (
    cap_moments,detect,score,OUT as SATURATION)
from ft_tc_crossing_scaling_measure import Envelope
from ft_tc_crossing_scaling_joint import (
    classify,quantized,bin_error,OUT as JOINT)
from ft_tc_upper_join import verified,box


class Saturation(unittest.TestCase):
    def test_atomic_monotonicity_and_null(self):
        for pop in ([0,0,0,0,4,7],[0,1,1,3,5],[1,1,3,6],[1,1,1,1]):
            prev=0
            for C in range(1,12):
                x=[min(i,C) for i in pop]
                ratio=Fraction(len(x)*sum(i*i for i in x),sum(x)**2)
                self.assertGreaterEqual(ratio,prev)
                prev=ratio
                y=[4095*i//C for i in x]
                M=10**7
                result=detect(len(y)*M,sum(y)*M,sum(k*k for k in y)*M)
                if ratio<=3:
                    self.assertFalse(result["negative"])
                if ratio>3.05:
                    self.assertTrue(result["negative"])
        self.assertFalse(detect(200,0,0)["negative"])
        with self.assertRaises(ArithmeticError):
            detect(2,10,120000)

    def test_cell_edge_and_density(self):
        # Uniform density on [0,1], q^2 ceiling 0.36 in a partial cell.
        env=Envelope([S]*7,[S]*7,[pt("0")]*5,7)
        P=cap_moments(env.density,env,pt(".36"))
        for j,v in enumerate(P):
            exact=Fraction(2,5)+Fraction(3,5*(2*j+1))
            self.assertLessEqual(v.lo,exact*S)
            self.assertGreaterEqual(v.hi,exact*S)
        self.assertIsNone(score(env,ONE,pt(".36"),pt("3")))

    def test_histogram_cosine_uncertainty(self):
        C=64
        q2=[0,.03,.24,.47,.56,1.33,7.15,10.8,32,63.999,64,1111]
        hist={}
        for value in q2:
            code=int(min(value/C,1)*4095)
            hist[code]=hist.get(code,0)+1
        n,m1,m2,sat,means=quantized(hist,12,C*ONE,pt(".5"))
        self.assertEqual((n,sat),(len(q2),2))
        bound=sat/n+bin_error(12,C*ONE,pt(".5")).hi/S
        for i,v in enumerate(means,1):
            exact=sum(cos(i*.5*sqrt(y)) for y in q2)/n
            self.assertLess(abs(exact-v.lo/S),bound)
        self.assertEqual(classify(hist)["binder"],detect(n,m1,m2))

    def test_joint_needs_both_rejections(self):
        M=10**7
        hist={0:7*M,30:M,120:M,480:M,950:M,2000:M,3000:M}
        self.assertTrue(classify(hist)["joint"])
        x=classify({0:9*M,1000:M,3500:M})
        self.assertTrue(x["binder"]["negative"])
        self.assertFalse(x["joint"])
        self.assertFalse(classify({4095:M})["joint"])
        with self.assertRaises(ArithmeticError):
            classify({4096:1})

    def test_certified_joint_power_and_source_hashes(self):
        sat=verified(SATURATION)
        trial=verified(JOINT)
        self.assertEqual(sat["cells"],trial["cells"])
        self.assertLess(box(trial["type_II_upper"]).hi,pt(".05").lo)
        self.assertEqual(trial["rows"][0]["N"],350)
        for row in trial["rows"]:
            for record in row["plans"]:
                for key in ("sign_margin","location_margin"):
                    self.assertGreater(box(record[key]).lo,box(trial["reserve"]).hi)
                self.assertLess(box(record["delta"]).hi,S)
                self.assertGreaterEqual(box(record["saturated_fraction"]).lo,
                                        box(record["tail"]).hi)
        p=trial["rows"][0]["plans"][0]
        self.assertEqual((p["target"],p["bits"],p["cap"]),("3",12,64))
        self.assertLessEqual(p["shots"],25000)


if __name__=="__main__":
    unittest.main()
