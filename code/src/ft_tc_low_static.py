"""Conditional static zero-mode readout at the two thermal peak settings.

Only the local bin ratios use the supplied chain curvature enclosures.
Normalized profiles on the full real line use the scaled sextic normal form.
Neither calculation traces the finite-N quantum Hamiltonian.
"""
import argparse
from functools import lru_cache
import hashlib
import json
from math import comb, exp, sqrt
from pathlib import Path
import platform
import subprocess

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import roots_legendre

from ft_tc_enclosure import I, ONE, ZERO, S, scaled

ROOT = Path(__file__).resolve().parents[2]
VALLEY = (ONE/3).sqrt()
CENTERS = (ZERO, ONE, VALLEY)
SIZES = (10**6, 10**9, 10**11, 10**12, 10**13, 10**14, 10**15)
WIDTHS = (".025", ".1")
PANELS = 128


def require(cond, label):
    if not cond:
        raise ArithmeticError(label)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def box(z):
    return I(*map(scaled,z))


def shape(y):
    """Unit barrier on the real signed displacement axis y=phi/Phi."""
    z = y*y
    return 27*z*(1-z)*(1-z)/4


def fourth_bound(center, w, a):
    """Absolute fourth derivative bound of exp(-a*U) on one readout bin."""
    y = center+I(-w.hi,w.hi)
    z = y*y
    d,dd,ddd,dddd = [I(v.mag()) for v in (
        27*y*(1-z)*(1-3*z)/2,
        27*(1-12*z+15*z*z)/2,
        27*y*(-24+60*z)/2,
        27*(-24+180*z)/2)]
    return a*a*a*a*d*d*d*d+6*a*a*a*d*d*dd+3*a*a*dd*dd+4*a*a*d*ddd+a*dddd


@lru_cache(maxsize=16)
def bin_nodes(k, half, n):
    center,w = CENTERS[k],I(half)
    return tuple(shape(center+w*(2*j-n)/n) for j in range(n+1))


def integral(k, w, a, n=PANELS):
    """Outward average density relative to the unsmeared central peak."""
    require(n>0 and n%2==0 and 0<w.lo==w.hi<=scaled(".1"), "Simpson bin")
    require(0<=a.lo==a.hi<=8*S, "exponent outside working range")
    total = ZERO
    for j,u in enumerate(bin_nodes(k,w.lo,n)):
        total += ((-a*u).exp())*(1 if j in (0,n) else 2+2*(j%2))
    h = 2*w/n
    err = h*h*h*h*fourth_bound(CENTERS[k],w,a)/180
    return total/(3*n)+I(-err.hi,err.hi)


def ratios(c,w,n=PANELS):
    """Bracket the weaker of the two distinct peak-to-valley ratios."""
    def mean(k):
        return I(integral(k,w,I(c.hi),n).lo,integral(k,w,I(c.lo),n).hi)
    central,side,valley = (mean(i) for i in range(3))
    require(min(central.lo,side.lo,valley.lo)>0,"bin precision")
    return I(min(central.lo,side.lo),min(central.hi,side.hi))/valley


def monotone(rate,w):
    # U has no additional extrema between the three positive-axis nodes.
    top = max(shape(c+r*w).hi for c in CENTERS[:2] for r in (-1,1))
    bottom = min(shape(VALLEY+r*w).lo for r in (-1,1))
    margin = rate*I(bottom)-rate*I(top)
    require(margin.lo>0,"cannot certify monotonicity in system size")
    return margin


def locate(rate,w):
    """Float proposals only. Integer witnesses are checked by interval Simpson."""
    margin = monotone(rate,w)
    nodes,weights = roots_legendre(48)
    u = [shape(c+nodes*(w.lo/S)) for c in (0,1,1/sqrt(3))]
    def proposal(sign):
        def residual(n):
            p = min(weights@np.exp(-n*(peak/S)*v) for v in u[:2])
            return p-2*(weights@np.exp(-n*(trough/S)*u[2]))
        peak,trough = ((rate.hi,rate.lo) if sign>0 else (rate.lo,rate.hi))
        return brentq(residual,0,7.9*S/rate.hi)
    lo = int(proposal(-1)*(1-1e-5))
    hi = int(proposal(1)*(1+1e-5))+1
    require(0<lo<hi,"integer bracketing")
    low,high = [ratios(rate*n,w) for n in (lo,hi)]
    require(low.hi<2*S<high.lo,"contrast not resolved")
    return dict(last_checked_below=lo,first_checked_above=hi,
                ratio_below=low.pair(),ratio_above=high.pair(),dlog_lower=margin.pair()[0])


def shot_test():
    """A preassigned, conditional counting design with exact rational tails."""
    n,k = 200,117
    # X is the number in the nominated peak bin among n paired-bin hits.
    false = sum(comb(n,r) for r in range(k,n+1))
    miss = sum(comb(n,r)*2**r for r in range(k))
    require(80*false<2**n and 80*miss<3**n,"four pair error budget")
    return dict(hits_per_pair=n,declare_peak_at=k,
                false_at_equal=false/2**n,miss_at_double=miss/3**n,
                four_pairs_false_bound=4*false/2**n,four_pairs_miss_bound=4*miss/3**n)


def profile(k):
    """Normalized sextic proxy by full quadrature and a finite Gauss check."""
    require(.01<=k<=10,"profile range")
    v = 1/sqrt(3)
    nodes,weights = roots_legendre(128)
    def integrate(j):
        def f(y):
            return y**j*exp(-k*shape(y))
        z,err,alternate = [],[],[]
        for a,b in ((0,v),(v,1),(1,4)):
            value,tail = quad(f,a,np.inf if b==4 else b,epsabs=2e-13,epsrel=2e-13)
            z.append(value)
            err.append(tail)
            x = (b+a+(b-a)*nodes)/2
            alternate.append((b-a)/2*(weights@(x**j*np.exp(-k*shape(x)))))
        return sum(z),z[0],max(abs(a-b) for a,b in zip(z,alternate)),sum(err)
    z,central,d0,e0 = integrate(0)
    m2,_,d2,e2 = integrate(2)
    require(max(d0,d2,e0,e2)<1e-10,"normalized profile quadrature")
    grid = np.linspace(0.,3.,121)
    return dict(kappa=k,partition=2*z,central_mass=central/z,one_side_mass=(1-central/z)/2,
                second_moment=m2/z,ratio=exp(k),quad_error_est=max(e0,e2),
                independent_grid_diff=max(d0,d2),density=np.exp(-k*shape(grid))/(2*z))


def normal_form():
    profiles = [profile(k) for k in (.01,.1,.5,1.,3.,10.)]
    for p in profiles:
        p["density"] = p["density"].tolist()
    return dict(y_nonnegative=np.linspace(0.,3.,121).tolist(),even=True,
                profiles=profiles,proxy="Signed sextic static mode, not finite-N quantum data")


def detuning(p,q,t,g,n):
    """Relative log-density change at fixed h=h_c versus h=0.

    The g test is exact for fixed T. The temperature scale uses only the
    derivative at coexistence. The off-coexistence test point need not be
    the displaced global minimum.
    """
    z = t/(n*p)
    require(0<z.lo<=z.hi<S and q.lo>0,"density probe")
    a,b = (ONE-z).sqrt(),(ONE+z).sqrt()
    # Rationalized increments avoid subtracting nearly equal couplings.
    return dict(T_linear_scale=(t*t/(n*q)).pair(),
                plus_g_for_log_one=(g*z/(a*(1+a))).pair(),
                minus_g_for_log_minus_one=(-g*z/(b*(1+b))).pair())


def setting(p,cut):
    x,t,b,h,g,phi2 = (box(p[k]) for k in ("x","T","curvature_bin","height","g","P"))
    wide = box(p["curvature"])
    require(wide.lo<=b.lo<=b.hi<=wide.hi,"curvature windows")
    require(min(x.lo,t.lo,b.lo,h.lo,phi2.lo,g.lo)>0,"nonpositive inputs")
    require(not (x-16*g*g*phi2).sign(),"normalization")
    require((x*121/100).hi<=scaled(cut),"readout extends past curvature proof")
    envelope = 2*b*x*x*x/27
    require(not (h-envelope).sign(),"inconsistent barrier")
    rate = envelope/t
    windows = {}
    for width in WIDTHS:
        w = I(scaled(width))
        bracket = locate(rate,w)
        drift = detuning(phi2,box(p["Q"]),t,g,bracket["first_checked_above"])
        windows[width] = dict(half_width_phi=(phi2.sqrt()*w).pair(),at_upper_N=drift,**bracket)
    examples = []
    for n in SIZES:
        z = rate*n
        r = dict(N=n,log_point_ratio=(h*n/t).pair())
        if z.hi<=8*S:
            r["bin_ratio_at_0p1"] = ratios(z,I(scaled(".1"))).pair()
        examples.append(r)
    return dict(g=g.pair(),T=t.pair(),phi=phi2.sqrt().pair(),kappa_per_site=(h/t).pair(),
                rate_on_windows=rate.pair(),windows=windows,examples=examples)


def run(path):
    doc = json.loads(path.read_bytes())
    for rel,digest in doc["hashes"].items():
        require(sha(ROOT/rel)==digest,"upstream file drift "+rel)
    require(doc["passed"] and doc["omega"]=="1" and doc["J"]=="-0.2","model")
    cases = []
    for row in doc["cases"]:
        if row["delta"] not in ("0.4001","0.4002"):
            continue
        cases.append(dict(delta=row["delta"],**{k:setting(row[k],row["cut"]) for k in ("P","Q")}))
    require(sorted(c["delta"] for c in cases)==["0.4001","0.4002"],"slices")
    source = Path(__file__).resolve()
    return dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                seed=None,J="-0.2",omega="1",python=platform.python_version(),
                scipy=scipy.__version__,numpy=np.__version__,panels=PANELS,
                hashes={p.relative_to(ROOT).as_posix():sha(p) for p in
                         (path,source,source.with_name("ft_tc_enclosure.py"))},
                assumptions="Infinite-chain potential only, flat real signed mode, at coexistence",
                cases=cases,shot_test=shot_test(),normal_form=normal_form(),passed=True)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",required=True,type=Path)
    cli.add_argument("--output",required=True,type=Path)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    doc = run(args.input.resolve())
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open("x",encoding="utf-8",newline="\n") as out:
        json.dump(doc,out,indent=2,allow_nan=False)
        out.write("\n")
    for z in doc["cases"]:
        for k in ("P","Q"):
            w = z[k]["windows"][".1"]
            print(z["delta"],k,w["last_checked_below"],w["first_checked_above"])
