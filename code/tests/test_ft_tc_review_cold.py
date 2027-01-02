"""Cross-compare the two independent zero-field response implementations."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_review_cold import (Box, alpha, analytic_margins, isolate,
                               logistic, slope, z_derivatives)
from ft_tc_crossing_atlas import stationary, I, scaled


class ReviewColdTests(unittest.TestCase):
    def overlap(self, a, b):
        self.assertLessEqual(a.lo,b.hi)
        self.assertLessEqual(b.lo,a.hi)

    def test_two_neighbours_versus_triples(self):
        for beta in ("0","2.73","3.74","4.8","10","20"):
            for field in ("0",".00001",".056023",".4",".55"):
                with self.subTest(t=beta,z=field):
                    old = stationary(I(scaled(beta)),I(scaled(field)))
                    t,z = Box(beta),Box(field)
                    e = (-t).exp()
                    d = 2*logistic(t,z)-1
                    k = 1-d*d
                    r = (d*d+e*k).sqrt()
                    w = e*k/(r*(1+r)*(1+r))
                    rt = k*(z*d-e*(1+z*d))/(2*r)
                    rate = 1+z*d+rt/r+2*rt/(1+r)
                    g,gt = slope(t,z,True)
                    self.overlap(Box("3.2")*alpha(t,z),Box(*old.v.pair()))
                    self.overlap(w*g,Box(*old.d.pair()))
                    self.overlap(w*(gt-rate*g),Box(*old.dd.pair()))

    def test_zero_field_identity(self):
        for beta in ("0","2.73","4.79","4.80","10"):
            t = Box(beta)
            self.overlap(slope(t,Box(0)),2-t/2*(2*logistic(t,Box(".5"))-1))

    def test_z_derivatives(self):
        step = Box("1e-10")
        for beta,field in [("3.73",".056023"),("2.739",".463"),("4.21",".375")]:
            t,z = Box(beta),Box(field)
            j = z_derivatives(t,z)
            self.overlap(slope(t,z),j.v)
            hi,lo = slope(t,z+step),slope(t,z-step)
            for difference in ((hi-lo)/(2*step)-j.d,
                               (hi+lo-2*j.v)/(step*step)-j.dd):
                self.assertLess(max(abs(difference.lo),abs(difference.hi)),1e-9)

    def test_bracket_and_tail(self):
        self.assertEqual(len(analytic_margins()),3)
        box = isolate()
        self.assertLess(Box(*box["T_DeltaDelta"]).hi,0)
        self.assertGreater(Box(*box["T"]).lo,Box(".292").hi)
