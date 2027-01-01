"""Independent closed-ring verification of FT-TC weak-field diagnostics."""
from decimal import Decimal as D, localcontext
from math import log
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_independent_rings import diagnose, horner, periodic, reconstruction


class RingTests(unittest.TestCase):
    def test_direct_periodic_hamiltonian(self):
        # Independent dense diagonalization, including both bonds of n=2.
        t,d = D(".255"),D(".21")
        h = D(".01")
        with localcontext() as ctx:
            ctx.prec = 66
            for n in (2,3,4):
                def local(op,i):
                    m = np.eye(1)
                    for j in range(n):
                        m = np.kron(m,op if i==j else np.eye(2))
                    return m
                z = [local(np.diag([1.,-1.]),i) for i in range(n)]
                x = [local([[0.,1.],[1.,0.]],i) for i in range(n)]
                ham = sum(-.2*z[i]@z[(i+1)%n]+.105*z[i]+.005*x[i] for i in range(n))
                expected = np.exp(-np.linalg.eigvalsh(ham)/float(t)).sum()
                series = periodic(t,d,n,5,64,[132])[132]
                self.assertLess(abs(float(horner(series,h*h))/expected-1),2e-13)

    def test_zero_longitudinal_field(self):
        # Thermodynamic Jordan-Wigner dispersion, independent of small rings.
        t,h = D(".23"),D(".012")
        with localcontext() as ctx:
            ctx.prec = 80
            series = reconstruction(t,D(0),4,78,165)["coefficients_R"]
            k = np.arange(1024)*np.pi/512
            energy = np.sqrt(.2**2+float(h)**2/4-.2*float(h)*np.cos(k))
            expected = float(t)*(np.log(np.cosh(energy/float(t))).mean()
                                 -log(np.cosh(.2/float(t))))
            self.assertLess(abs(expected-float(h*h*horner(series,h*h))),1e-15)

    def test_stationary_and_control(self):
        with localcontext() as ctx:
            ctx.prec = 60
            point = diagnose([D(".2"),D(".0002"),-D(1)])
            self.assertLess(abs(point["h"]-D(".01")),D("1e-48"))
            self.assertGreater(point["depth"],0)
            samples = diagnose([D(".2"),-D(".0002"),-D(1)])["probes"]
            self.assertTrue(all(z["D_local"]>0 for z in samples))
            with self.assertRaises(ArithmeticError):
                diagnose([D(".2"),D(".0002"),D(1)])
