"""Independent analytic and synthetic controls for the fixed-g scans."""
from decimal import Decimal as D
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.special import expit

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_deep_static import Model, grid, average
from ft_tc_deep_static_fit import fit_packet, moments, recover
from ft_tc_deep_static_shots import draws, summarize


def fixture():
    # F(x,beta)=-M+b(x-xc)^2+d(beta-8), with a known coexistence point.
    b,xc,d = D(".009"),D(".0004"),D(".00003")
    def line(a,s=0):
        return [[str(a)]*2,[str(s)]*2]+[["0"]*2]*126
    c = [line(D("-.2")+b*xc*xc+d*4/7,10*d/7),line(-2*b*xc),line(b)]+[line(0)]*4
    data = dict(order=7,degree=300,N=128,rows=[dict(delta="0.4001",curves=c)])
    return Model(data,"0.4001",[".125"]*2,".001")


class DeepStaticTests(unittest.TestCase):
    def test_reference_and_cancellation(self):
        m = fixture()
        self.assertAlmostEqual(m.x,.0004,places=17)
        self.assertAlmostEqual(m.p,.00008,places=17)
        self.assertAlmostEqual(m.q,9.6e-8,places=19)
        self.assertAlmostEqual(27*m.height/(4*m.sextic),1.,places=12)
        self.assertEqual(m.well(0.),m.well(1.))
        self.assertEqual(m.well(1.),0.)
        self.assertLess(m.check_change(.1250001),1.e-21)
        mean = m.observations(np.array([m.t]),8*10**12)[0][0]
        exact = m.p*moments([0.],8*10**12*m.sextic/m.t)[0][0]
        self.assertAlmostEqual(mean,exact,places=16)

    def test_laplace_and_jacobian(self):
        t = np.linspace(-3.,3.,7)
        a = 600.
        y,dz,db = moments(t,a)
        f = expit(t)
        leading = .5+f*(t/2-1.5)+f*(1-f)*(t*t/4-1.5*t)
        self.assertLess(max(abs(y-f-leading/a)),30/a**2)
        h = 1.e-4
        for actual,lo,hi in ((dz,(t-h,a),(t+h,a)),(db,(t,a*np.exp(-h)),(t,a*np.exp(h)))):
            deriv = (moments(*hi)[0]-moments(*lo)[0])/(2*h)
            np.testing.assert_allclose(actual,deriv,atol=2.e-9,rtol=0)

    def test_blind_with_unknown_affine_background(self):
        scans = []
        for n in (4*10**12,8*10**12):
            m = fixture()
            t = grid(m.t,n)
            u = (t-m.t)*m.q*n/m.t**2
            values = .001+3*(t-m.t)+m.p*moments(u,n*m.sextic/m.t,degree=72)[0]
            scans.append(dict(T=t.tolist(),mean=values.tolist(),N=n))
        rows = fit_packet({"unknown":scans})["unknown"]
        for r in rows:
            self.assertLess(abs(r["sextic"]["P"]/m.p-1),1.e-7)
            self.assertLess(abs(r["sextic"]["Q"]/m.q-1),1.e-7)
            f = r["fit"]
            self.assertLess(abs(f["P_corrected"]-m.p),abs(f["p"]-m.p))
        self.assertIn("extrapolated",rows[1])

    def test_jitter_and_rejections(self):
        m = fixture()
        n = 32*10**12
        t = grid(m.t,n)
        y = average(m,n,t,24)
        f = recover(t,y,n)
        g = recover(t,y,n,jitter=1.e-8)
        self.assertGreater(abs(f["Q_corrected"]/m.q-1),.1)
        self.assertLess(abs(g["Q_corrected"]/m.q-1),.01)
        with self.assertRaises(ValueError):
            recover(t[::-1],y,n)
        with self.assertRaises(ValueError):
            recover(t,np.ones_like(y),n)

    def test_shots_and_failures(self):
        p = np.array([[1.,0.],[0.,1.]])
        samples = list(draws(np.random.default_rng(42),p,np.array([1.,2.]),9,16))
        np.testing.assert_array_equal(samples,np.array([[1.,2.]]*9))
        truth = np.array([[2.,1.],[1.,2.]])
        vals = np.repeat(truth[None],3,axis=0)
        vals[1,0,0] = np.nan
        vals[2,0,1] = 1.4
        result = summarize(vals,truth)
        self.assertEqual(result["rejections"],1)
        self.assertEqual(result["correct_rankings"],2)
        self.assertEqual(result["all_within_two_percent"],1)


if __name__=="__main__":
    unittest.main()
