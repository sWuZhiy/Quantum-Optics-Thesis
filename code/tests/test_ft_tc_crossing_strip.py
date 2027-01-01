"""Independent controls for the continuous longitudinal strip."""
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_bridge_thermal import response
from ft_tc_crossing_strip_audit import run as audit
from ft_tc_crossing_strip_cold import (count, determinant, lowest, ground_above,
                                       global_bands)
from ft_tc_crossing_strip_far import transfer, cross_norm
from ft_tc_crossing_strip_hot import panels, node, digest, sources
from ft_tc_crossing_strip_join import run
from ft_tc_crossing_strip_local import Family, Strip, DOMAIN, D0, horner, matrix
from ft_tc_crossing_strip_shift import DeltaSlope, partials
from ft_tc_enclosure import quartic_box, I, ONE
from ft_tc_scale_field import point, box, power, dot
from ft_tc_sextic_box import sextic_box
from ft_tc_strong_window_nodes import encode
from ft_tc_upper_join import verified

RUN = ROOT/"results"/"runs"/"2027-01-02-ft-tc-crossing"/"strip"


class ColdStripTests(unittest.TestCase):
    def test_sector_counts_against_unreduced_determinant(self):
        d,x = F(".398775"),F(".00313")
        for n in (5,6):
            for energy in map(F,("1.196","1.602","2.4")):
                den = lcm(5,d.denominator,2*x.denominator,energy.denominator)
                direct = determinant(n,d,x,energy,den,False,True)
                self.assertEqual(direct,count(n,d,x,energy))
            lo,hi = lowest(n,d,x)
            self.assertEqual(count(n,d,x,lo,True),0)
            self.assertEqual(count(n,d,x,hi,True),1)

    def test_continuous_cold_data(self):
        data = verified(RUN/"cold.json")
        self.assertEqual(global_bands(),data["uniform"])
        for row in data["cells"]:
            self.assertGreater(F(row["gain_min"]),0)
            self.assertGreater(F(row["trial"]["thermal"]),0)
            self.assertLess(F(row["abs_Q_max"]),F("1.1e-8"))
        self.assertRaises(ArithmeticError,ground_above,F(".399"),F(0),F(".01"),F(1),F(0))

    def test_small_ring_trial_against_diagonalization(self):
        for cell in verified(RUN/"cold.json")["cells"][::19]:
            d = sum(map(F,cell["delta"]))/2
            x = float(F(cell["trial"]["x"]))
            m = float(sum(map(F,cell["trial"]["m"]))/2)
            for t in (.01,.06):
                def pressure(n):
                    h = np.zeros((1<<n,1<<n))
                    for i,row in enumerate(h):
                        bits = [(i>>j)&1 for j in range(n)]
                        row[i] = float(d)*sum(bits)+.4*sum(v!=bits[j-1] for j,v in enumerate(bits))
                        for j in range(n):
                            row[i^(1<<j)] = -.5*x**.5
                    eig = np.linalg.eigvalsh(h)
                    return -eig[0]+t*np.log1p(np.exp((eig[0]-eig[1:])/t).sum())
                q = np.exp(-float(d)/t)
                z = np.exp(-(float(d)+.8)/t)
                p0 = t*np.log1p(2*z/(1-q+np.sqrt((1-q)**2+4*z)))
                # Double precision is only a check. The cold certificate uses rational inertia.
                self.assertGreater((pressure(6)-pressure(5)-p0)/x,m-1.e-11)


class StripChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.family = Family(RUN)

    def test_interpolation_and_mixed_derivatives(self):
        for nodes in ((-1,1),(-1,0,1),tuple(range(-3,4))):
            u = point("-.3462")
            for j in range(len(nodes)):
                power_values = [power(i*ONE,j) for i in nodes]
                v = [dot(row,power_values) for row in matrix(nodes)]
                self.assertEqual((horner(v,u)-power(u,j)).sign(),0)
        for y,s in ((".398613",".14719"),(".399428",".1018")):
            d,t = point(y),point(s)
            c,w = Strip(self.family,d), DeltaSlope(self.family,d)
            a = c.at(t).a
            f = quartic_box(t,d)
            self.assertEqual((a[0][0]+response(t,d).v).sign(),0)
            self.assertEqual((a[1][0]-f.v).sign(),0)
            self.assertEqual((a[2][0]-sextic_box(t,d)["a6"]).sign(),0)
            self.assertEqual((w.at(t).a[1][0]-f.d).sign(),0)
            self.assertEqual((a[1][1]+quartic_box(t,d,"beta").d/(t*t)).sign(),0)

    def test_partial_derivative_secants(self):
        a,b = point(".398999"),point(".399001")
        t = point(".131")
        values = [Strip(self.family,z).arc(t) for z in (a,b)]
        v = I(a.lo,b.hi)
        z = partials(Strip(self.family,v),DeltaSlope(self.family,v),t)
        for key,target in (("P","P_d"),("Q","Q_d"),("Pt","P_Td"),("Qt","Q_Td")):
            diff = (values[1][key]-values[0][key])/(b-a)
            self.assertEqual((diff-z[target]).sign(),0)

    def test_transport_and_hot_traces(self):
        beta,x = point("8.25"),point(".017")
        self.assertGreater(transfer(beta)["e"].lo,0)
        spec = panels()[2]
        self.assertEqual(spec.label,"0.3985")
        old,new = encode(spec,31),node(spec,31)
        self.assertTrue(all(l<=b and a<=r for (l,r),(a,b) in zip(old,new,strict=True)))
        # Fixed, identical endpoints give the Hilbert-Schmidt cross norm before
        # division by lambda(0)^2. The two constant paths are subtracted.
        a = point(".8")+D0
        p = (-beta*a).exp()
        y = (-2*beta*D0).exp()
        q = point(".8")-D0
        direct = ((beta*((a*a+x).sqrt()-a)/2).exp()-1+
                  (-beta*((a*a+x).sqrt()+a)/2).exp()-p+
                  y*((beta*((q*q+x).sqrt()-q)/2).exp()-1)+
                  y*(-beta*((q*q+x).sqrt()+q)/2).exp()-p)
        self.assertGreater(direct.lo,0)
        self.assertLess(direct.hi,cross_norm(beta,x).lo)

    def test_negative_beta_and_secants(self):
        old = verified(RUN/"audit.json")
        new = audit(RUN)
        self.assertEqual(old["negative_beta"],new["negative_beta"])
        self.assertEqual(old["secants"],new["secants"])
        self.assertEqual(len(old["negative_beta"]["slices"]),7)

    def test_seams_and_endpoint_sharpening(self):
        data = verified(RUN/"join.json")
        current = run(RUN)
        for k in ("delta","bounds","d_dDelta","cold_margins","bridge"):
            self.assertEqual(data[k],current[k])
        self.assertEqual(data["delta"],DOMAIN.pair())
        for k,r in (("dT",".013"),("dg",".000048"),("contrast_P",".22"),("contrast_Q",".39")):
            self.assertGreater(box(data["bounds"][k]).lo,point(r).hi)
        hot = verified(RUN/"hot"/"status.json")
        self.assertEqual(hot["sha256"],digest(RUN/"hot"/"grid.jsonl.gz"))
        self.assertEqual(hot["hashes"],sources())


if __name__=="__main__":
    unittest.main()
