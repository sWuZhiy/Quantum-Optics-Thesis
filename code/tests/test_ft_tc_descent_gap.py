"""Independent checks on the activated low-field calculations."""
import hashlib
import json
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_descent_gap import Periodic,level,Doublet
from ft_tc_descent_gap_band import SOURCE,Dilute,band,curvature
from ft_tc_descent_gap_local import control,stiffness
from ft_tc_descent_gap_cold import inspect


class ActivatedSpectrum(unittest.TestCase):
    def test_translation_blocks(self):
        for n in (7,8):
            ring=Periodic(n)
            h,d=.637,.175
            states=np.arange(1<<n)
            z=2*((states[:,None]>>np.arange(n))&1)-1
            energy=.2*(n-(z*np.roll(z,1,axis=1)).sum(axis=1))+d*(z>0).sum(axis=1)
            full=np.diag(energy)
            full[states[:,None],states[:,None]^(1<<np.arange(n))]=-h/2
            ev=[]
            for j in range(n//2+1):
                b,u,x=ring.block(j)
                e=np.linalg.eigvalsh(np.diag(b+d*u)-h*x.toarray())
                ev.extend(np.repeat(e,1 if 2*j in (0,n) else 2))
            np.testing.assert_allclose(sorted(ev),np.linalg.eigvalsh(full),atol=1e-12,rtol=0)

    def test_momentum_slope_and_stiffness(self):
        d,h=.15,.65
        block=Periodic(9).block(1)
        step=1e-5
        a=level(block,h+step,d)[0]
        b=level(block,h-step,d)[0]
        self.assertAlmostEqual((a-b)/(4*h*step),level(block,h,d)[1],places=7)
        z=Doublet(10)
        p=z.at_field(d)
        self.assertAlmostEqual(p['kappa'],stiffness(z,p),places=7)

    def test_fourier_quadratic(self):
        d=dict(x=.4,gap=.5,gap_x=-.02,kappa=.075)
        d["spectrum"]=[dict(gap=.5+.42*(1-np.cos(k)),gap_x=-.02+.28*(1-np.cos(k)))
                       for k in np.arange(1,6)*np.pi/5]
        for mode in (1,2):
            z=curvature(d,mode)
            for key,val in (("a",.21),("ax",.14),("c",-.42/24),("cx",-.28/24)):
                self.assertAlmostEqual(z[key],val,places=12)
            for m in (35,36):
                e,b,w=band(d,mode,m)
                self.assertAlmostEqual(e@w,.92,places=13)
                self.assertAlmostEqual(b@w,.26,places=13)

    def test_local_derivative(self):
        p=json.loads(SOURCE.read_bytes())["rings"][2]["fields"][3]
        a=Dilute(p,2,2048)
        t=.003
        dt=1e-8
        f,df=a.scaled(t)
        y1=a.scaled(t+dt)[0]
        y2=a.scaled(t-dt)[0]
        self.assertAlmostEqual(p["gap"]*f+t*t*(y1-y2)/(2*dt),df,places=13)
        v=control(14,p,.0001,-.001,.003,1.)
        self.assertGreater(v["error"],0)
        self.assertLess(v["derivative_error"],1e-150)

    def test_initial_sign(self):
        z=Doublet(10)
        self.assertFalse(inspect(z,.145)["initial_only"])
        self.assertTrue(inspect(z,.15)["initial_only"])

    def test_saved_outputs(self):
        for name in ("spectra","band","heat","survey","local","cold"):
            s=json.loads(SOURCE.with_name(name+".json").read_bytes())
            self.assertTrue(s["passed"])
            self.assertIsNone(s["seed"])
            for path,digest in s["hashes"].items():
                self.assertEqual(hashlib.sha256((Path(__file__).resolve().parents[2]/path).read_bytes()).hexdigest(),digest)
