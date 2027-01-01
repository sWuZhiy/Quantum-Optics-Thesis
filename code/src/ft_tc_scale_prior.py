"""Numerically re-read a different Dicke-Ising model (yy/z/x).

Gammelmark & Mølmer, NJP 13, 053035 (2011), arXiv:1102.1905,
Eqs. (7)-(9), Fig. 4. These temperature cuts are our reconstruction.
All energies divided by J, k_B=1, t=1/beta_tilde, h=h_static/J,
w=omega*J/(4*g**2), u=sqrt(h**2+x_tilde**2). No FT-TC data used.
"""
import argparse
import hashlib
import json
from math import cos, hypot, log1p, exp, pi, sqrt, tanh
from pathlib import Path
import platform
import subprocess

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq


ROOT = Path(__file__).resolve().parents[2]
CASES = (
    ("Fig. 4, cyan curve, chosen horizontal cut", .30, .302, (.32, .47), (.62, .72), 1),
    ("additional parameters chosen here", .10, .2993, (.18, .36), (.88, .92), 2),
)
GRIDS = ((128, 128), (256, 256), (512, 512))


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


class Cut:
    def __init__(self, h, w, nk, nu):
        # |d f_spin / du| <= 1. Beyond the last grid point F strictly increases.
        require(w > 0 and 0 < h < 1/(2*w), "invalid cut")
        self.h, self.w = h, w
        self.cosine = np.cos(pi*(np.arange(nk)+.5)/nk)
        self.grid = np.linspace(h, 1/(2*w), nu+1)

    def energy(self, u):
        return np.sqrt((u-1)**2 + 2*u*(1-self.cosine))

    def potential(self, u, t):
        z = self.energy(u)/t
        return float(self.w*u*u - t*np.logaddexp(z, -z).mean())

    def slope(self, u, t):
        e = self.energy(u)
        return 2*self.w*np.squeeze(u) - (np.tanh(e/t)*(u-self.cosine)/e).mean(axis=-1)

    def curvature(self, u, t):
        e = self.energy(u)
        a = np.tanh(e/t)
        q = (u-self.cosine)/e
        return float(2*self.w - ((1-a*a)*q*q/t + a*(1-q*q)/e).mean())

    def entropy(self, u, t):
        z = self.energy(u)/t
        return float((np.logaddexp(z, -z)-z*np.tanh(z)).mean())

    def candidates(self, t):
        """Keep endpoint, interior maxima and minima. Tangencies may be missed."""
        slopes = self.slope(self.grid[:, None], t)
        roots = [self.h]
        for i in np.flatnonzero(slopes[:-1]*slopes[1:] <= 0):
            r = brentq(self.slope, *self.grid[i:i+2], args=(t,), xtol=1e-14)
            if r > roots[-1]+1e-11:
                roots.append(float(r))
        ref = self.potential(self.h, t)
        return [dict(u=u, x=sqrt((u-self.h)*(u+self.h)),
                     difference=self.potential(u, t)-ref,
                     F_u=float(self.slope(u, t)), F_uu=self.curvature(u, t))
                for u in roots]

    def gap(self, t):
        minima = [z for z in self.candidates(t)[1:] if z["F_uu"] > 0]
        require(minima, "missing nonzero minimum")
        return min(minima, key=lambda z:z["difference"])

    def check_integral(self, u, t):
        # Independent adaptive quadrature of difference and derivative.
        def integrands(k):
            def spin(y):
                e = hypot(y-cos(k), np.sin(k))
                return e + t*log1p(exp(-2*e/t)), tanh(e/t)*(y-cos(k))/e
            e, slope = spin(u)
            return (self.w*(u*u-self.h**2)-e+spin(self.h)[0], 2*self.w*u-slope)
        return [quad(lambda k:integrands(k)[j], 0, pi, epsabs=1e-13)[0]/pi for j in (0,1)]

    def crossing(self, span, order, entering):
        objective = (lambda t:self.gap(t)["difference"]) if order == 1 else (
            lambda t:self.slope(self.h, t))
        t = brentq(objective, *span, xtol=1e-14)
        rows = self.candidates(t)
        ref = rows[0]
        if order == 1:
            other = self.gap(t)
            u = other["u"]
            require(ref["F_u"] > 0 and other["F_uu"] > 0 and
                    abs(other["difference"]) < 1e-12 and
                    min(r["difference"] for r in rows) > -1e-12, "not coexisting")
            ds = self.entropy(u,t)-self.entropy(self.h,t)
            require((ds if entering else -ds)>0, "wrong entropy direction")
            jump = other["x"]
        else:
            # At F_u(h)=0 the x_tilde^4 coefficient is F_uu(h)/(8*h**2).
            require(abs(ref["F_u"]) < 1e-12 and ref["F_uu"] > 0 and
                    all(r["difference"] > 0 for r in rows[1:]), "not continuous")
            u, ds, jump = self.h, 0., 0.
        residuals = self.check_integral(u, t)
        require(max(map(abs,residuals)) < 1e-11, "quadrature disagreement")
        probes = []
        for side in (-1,1):
            s = t + side*1e-4
            points = self.candidates(s)
            eq = min(points, key=lambda r:r["difference"])
            require((eq["x"] > 0)==((side>0)==entering), "temperature probe")
            probes.append(dict(t=s, x=eq["x"], difference=eq["difference"]))
        return dict(t=t, order=order, jump=jump, entropy_SR_minus_NP=ds,
                    absorbed_heat=t*abs(ds), adaptive_residuals=residuals,
                    candidates=rows, probes=probes)

    def sample(self):
        # Cross-check the number and orientation of transitions on a coarser T scan.
        traces = []
        for t in np.linspace(.1,1.,91):
            row = min(self.candidates(float(t)), key=lambda r:r["difference"])
            traces.append(dict(t=float(t), x=row["x"], difference=row["difference"]))
        phases = [r["x"]>0 for r in traces]
        require(not phases[0] and not phases[-1] and
                sum(a!=b for a,b in zip(phases,phases[1:]))==2, "unexpected phase scan")
        return traces


def evaluate():
    cases = []
    for label,h,w,left,right,exit_order in CASES:
        levels = []
        for nk,nu in GRIDS:
            cut = Cut(h,w,nk,nu)
            crossings = [cut.crossing(left,1,True), cut.crossing(right,exit_order,False)]
            levels.append(dict(nk=nk, nu=nu, crossings=crossings, scan=cut.sample()))
        drift = {}
        for key in ("t","jump","absorbed_heat"):
            drift[key] = max(abs(row[key]-ref[key]) for z in levels[:-1]
                             for row,ref in zip(z["crossings"], levels[-1]["crossings"], strict=True))
        require(max(drift.values())<1e-9, "unconverged diagnostic")
        cases.append(dict(source=label, h=h, w=w, brackets=[left,right],
                          levels=levels, max_abs_drift=drift))
    source = Path(__file__).resolve()
    return dict(seed=None, base=subprocess.check_output(
        ["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
        hashes={source.relative_to(ROOT).as_posix():hashlib.sha256(source.read_bytes()).hexdigest()},
        python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
        doi="10.1088/1367-2630/13/5/053035", source="arXiv:1102.1905 Eq.(8), Fig.4",
        model="yy/z/x, not zz/z/x. J=1. t=1/beta_tilde, w=omega*J/(4*g^2), x=2*g*x_physical/J.",
        scope="Our numerical reanalysis of the full integral, not values reported by the authors. "
              "Scans and quadrature residuals are diagnostics, not rigorous error or uniqueness bounds.",
        cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    path = parser.parse_args().output
    data = evaluate()
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x",encoding="utf8",newline="\n") as fp:
        json.dump(data,fp,indent=2,allow_nan=False)
        fp.write("\n")
    for case in data["cases"]:
        print(case["h"],case["w"],case["max_abs_drift"])
        for v in case["levels"][-1]["crossings"]:
            print(v["order"],v["t"],v["jump"],v["absorbed_heat"])
