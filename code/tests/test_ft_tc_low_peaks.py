"""New cold arcs: moment changes, off-node response and peak diagnostics."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))

from ft_tc_enclosure import S, ZERO
from ft_tc_low_moments import graph
from ft_tc_low_peaks import check, peak, pair
from ft_tc_low_surface import bounds, Chart, point, box, rem
from ft_tc_low_refine import Refined, remainder
from ft_tc_upper_join import verified

RUN = ROOT/"results/runs/2027-01-01-ft-tc-lower"


def middle(v):
    return (v.lo+v.hi)/(2*S)


class ColdResponse(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = verified(RUN/"chart.json")
        cls.fine = verified(RUN/"moments.json")
        cls.new = verified(RUN/"refined.json")["cases"]
        cls.charts = [Refined(dict(base=cls.data,fine=cls.fine),z["delta"],point(z["cut"]))
                      for z in cls.new]

    def test_two_flip_moment_and_zero(self):
        for n in (8,9):
            rows,diag,_ = graph(n)
            self.assertEqual(sum(count for _,count in diag),2**n)
            v = [0]*(len(rows)+1)
            for i,count in diag:
                v[i] = 1
            def flip(v):
                return [sum(v[j] for j in row[1:]) for row in rows]+[0]
            for m in (n,3*n*n-2*n):
                v = flip(flip(v))
                for i,count in diag:
                    self.assertEqual(sum(v[i:i+8]),m)

    def test_domain_and_contour(self):
        _,disks,_ = bounds()
        self.assertEqual(len(disks),22)
        self.assertTrue(all(float(row["gap"])>0 for row in disks))
        for c in self.charts:
            with self.assertRaises(ArithmeticError):
                c.at(point(".099999"))
            with self.assertRaises(ArithmeticError):
                c.arc(point(".14"))
            self.assertEqual(remainder(ZERO,3).hi,0)
            for j in range(4):
                self.assertLess(remainder(c.cut,j).hi,rem(c.cut,j).lo//25)

    def test_other_temperature_and_sextic(self):
        for c in self.charts:
            self.assertEqual(len(check(c)),5)
            old = Chart(self.data,c.label,c.cut)
            for t in (".1123",".12561",".1357"):
                a,b = c.at(point(t)),old.at(point(t))
                for u,v in zip(a.a[:6],b.a,strict=True):
                    self.assertTrue(all(not (i-j).sign() for i,j in zip(u,v,strict=True)))
                self.assertEqual(a.gain(ZERO).sign(),0)

    def test_stationarity_and_temperature_derivatives(self):
        for c in self.charts:
            t,h = point(".124"),point(".00001")
            a,b,z = (c.arc(v) for v in (t-h,t+h,t))
            self.assertFalse(c.at(t).val(z["x"],1).sign())
            for k in ("P","Q"):
                d = middle(b[k]-a[k])/middle(2*h)
                dd = middle(b[k+"t"]-a[k+"t"])/middle(2*h)
                self.assertAlmostEqual(d/middle(z[k+"t"]),1,delta=.001)
                self.assertAlmostEqual(dd/middle(z[k+"tt"]),1,delta=.004)

    def test_peak_replay(self):
        for c,z in zip(self.charts,self.new,strict=True):
            for k in ("P","Q"):
                self.assertEqual(pair(peak(c,k,z["cells"])),z[k])
            self.assertGreater(z["width_gain"],50)
            self.assertTrue(all(box(cell["St"]).lo>0 for cell in z["cells"]))
        for name in ("P_contrast","Q_contrast","dT","dg","abs_dP","abs_dQ"):
            a,b = [box(z["metrics"][name]) for z in self.new]
            self.assertGreater(a.lo,b.hi)
            self.assertGreater(b.lo,0)


if __name__=="__main__":
    unittest.main()
