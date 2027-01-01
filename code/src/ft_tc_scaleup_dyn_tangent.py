"""Inner scale of a latent-heat cancellation, tested on a normal form only.

All quadratures here are over a polynomial test potential. There is no
microscopic finite-size simulation in this script.
"""
import argparse
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.special import expit, roots_legendre

from ft_tc_global_report import ROOT, write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified

FOLD = ROOT/"results"/"runs"/"2027-01-01-ft-tc-scaleup"/"field"/"fold.json"


def contrast(c, r):
    """Dimensionless hot minus cold means in order (light, heat)."""
    if not c >= 0 or not 0 < r < 1:
        raise ValueError("expect c>=0 and 0<r<1")
    plus = expit(c*(r-r*r/2))
    minus = expit(c*(-r-r*r/2))
    return np.array([plus-minus, (1-r)*plus-(1+r)*minus])


def crossing(r, tolerance=.05):
    if not 0 < r < tolerance < 1:
        raise ValueError("the hot-side bias already reaches tolerance")
    def err(c):
        return contrast(c, r)[1]-(1-tolerance)
    hi = 1/r
    while err(hi) < 0:
        hi *= 2
    return brentq(err, 0, hi)


def parameters(file):
    fold = verified(file)
    q = fold["constants"]
    def mid(pair):
        return sum(map(float, pair))*.5
    return dict(B=mid(q["B_first"]), C=mid(q["a6"]), b=mid(q["b"]),
                tc=mid(fold["T"]))


def polynomial(c, r, s, p, order, cutoff, *, B, C, b, tc):
    """Positive h half-line with the exact sextic form at finite s.

    z = sqrt(c C b/B)*sqrt(s)*(h-h_center)/eps is local to each well.
    A common measure factor cancels. Include the linear energy term inside
    this quadrature and let integration decide whether it cancels.
    """
    eps = s**p
    t, T = tc-s, tc-s+r*eps
    x0 = b*s
    hp = np.sqrt(b*(s-r*eps))
    width = eps/np.sqrt(s*c*C*b/B)
    boundary = hp/(2*width)
    demand(0 < s < tc and p > 1 and boundary > cutoff, "separated test intervals")
    z, w = roots_legendre(order)
    breaks = np.array([0, .25, .5, 1, 2, 4, 8, 16, cutoff], float)
    a, a1 = breaks[:-1, None], breaks[1:, None]
    zz = ((a+a1+(a1-a)*z)/2).ravel()
    ww = ((a1-a)*w/2).ravel()
    integrals = np.zeros(4)
    for ordered, sign in ((False, 1), (True, -1), (True, 1)):
        dh = sign*width*zz
        x = (hp+dh)**2 if ordered else dh*dh
        dx = dh*(dh+2*hp) if ordered else x-hp*hp
        D = x*(C*dx**2-B*eps**2*(r-r*r/2))
        DT = x*(2*b*C*dx-B*eps*(1-r))
        density = ww*np.exp(-(t/T)*c*D/(x0*B*eps**2))
        integrals += [density.sum(), density@(x/x0),
                      density@((D-T*DT)/(t*x0*B*eps)), int(ordered)*density.sum()]
    return integrals[1:]/integrals[0]


def run(path=FOLD):
    args = parameters(path)
    roots = []
    for r in (.01, .02, .04):
        c = crossing(r)
        roots.append(dict(r=r, c=c, ratios=contrast(c,r).tolist()))
    rows = []
    c, r = roots[1]["c"], roots[1]["r"]
    target = contrast(c, r)
    for p in (1.5, 2., 3.):
        for s in (.02, .005, .00125, .0003125):
            grid = []
            for order, cutoff in ((12,24), (24,32), (48,48)):
                def value(signed):
                    return polynomial(c, signed, s, p, order, cutoff, **args)
                plus, minus, zero = map(value, (r,-r,0.))
                grid.append(dict(order=order,cutoff=cutoff,
                                 ratios=[*(plus[:2]-minus[:2]), zero[2]]))
            v = np.array([row["ratios"] for row in grid])
            drift = float(max(abs(v[-1]-v[-2])))
            err = float(max(abs(v[-1]-np.r_[target,.5])))
            demand(drift < 1.e-11 and (s != .0003125 or err < .001),
                   "normal form convergence")
            rows.append(dict(p=p,s=s,grid=grid,drift=drift,max_error=err))
    return dict(**provenance(("scaleup_dyn_tangent","scale_field","upper_join",
                              "open_trace","global_report"),(path,)),
                passed=True, numpy=np.__version__, scipy=scipy.__version__,
                scope="Polynomial normal form only. No finite-section validation.",
                parameters=args, roots=roots, r=r, c=c, target=[*target,.5],
                columns=["light","heat","ordered mass at r=0"], rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    cli = parser.parse_args()
    if cli.output.exists():
        raise FileExistsError(cli.output)
    write(cli.output,run())
