"""Microscopic origin of the finite-T maximum, J=-0.2, omega=1, Pauli convention.

H_s = J sum zz + Delta/2 sum z + h/2 sum x, h = 4g phi, kB=hbar=1.
Only derivatives at h=0, in the thermodynamic limit. No global minimization.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import math
from itertools import product
import numpy as np

from ft_tc_landau_paths import confluent_simplex
from ft_tc_quartic import adjacent_pair_kernel


def decompose(T, J, delta):
    """Signed contributions to f_spin's h^4 coefficient for the infinite chain."""
    if not T > 0:
        raise ValueError("T must be positive")
    spins = (-1, 1)
    k = np.array([[math.exp(-(J*s*t + delta*(s+t)/4)/T)
                   for t in spins] for s in spins])
    lam, vec = np.linalg.eigh(k)
    rho = float(lam[0]/lam[1])
    if 1-rho < 1e-12:
        raise ValueError("ill-conditioned zero-field transfer gap")
    vec = abs(vec[:,1])
    pi = vec**2
    P = k * vec[None,:] / (lam[1]*vec[:,None])
    b, gap = {}, {}
    m = np.zeros(2)
    I = 0.
    for l,s,t in product(range(2), repeat=3):
        a = -spins[s]*(delta+2*J*(spins[l]+spins[t]))
        gap[l,s,t] = a
        b[l,s,t] = confluent_simplex(1/T,(0.,a,0.))
        m[l] += P[l,s]*P[s,t]*b[l,s,t]
        I += pi[l]*P[l,s]*P[s,t]*confluent_simplex(1/T,(0.,a,0.,a,0.))
    mu = pi @ m
    pair = 0.
    for l,s,t,r in product(range(2), repeat=4):
        a, c = gap[l,s,t], gap[s,t,r]
        both = a+c+4*J*spins[s]*spins[t]
        pair += pi[l]*P[l,s]*P[s,t]*P[t,r]*adjacent_pair_kernel(1/T,a,c,both)
    site = T/16*(mu**2/2-I)
    bond = T/16*(mu**2-pair)
    tail = -T/16*pi.prod()*(m[1]-m[0])**2/(1-rho)
    conditional = np.zeros(2)
    for l,t in product(range(2),repeat=2):
        x = delta+2*J*(spins[l]+spins[t])
        q = math.tanh(x/(2*T))/(T*x) if x else 1/(2*T*T)
        conditional[l] += (P @ P)[l,t]*q
    if max(abs(m - conditional)) > 1e-10:
        raise ArithmeticError("conditional response mismatch")
    return dict(a4=site+bond+tail, site=site, bond=bond, tail=tail, core=site+bond,
                mu=mu, m_minus=m[0], m_plus=m[1], p_plus=pi[1], rho=rho)

J = -.2
TERMS = ("site", "bond", "core", "tail", "a4")


def root(fn, l, r):
    fl, fr = fn(l), fn(r)
    if not (math.isfinite(fl) and math.isfinite(fr) and fl*fr < 0):
        raise ValueError("expected a strictly bracketed root")
    for _ in range(48):
        m = (l+r)/2
        fm = fn(m)
        if not math.isfinite(fm):
            raise ArithmeticError("non-finite objective")
        if fm == 0:
            return m
        if fm*fl < 0:
            r = m
        else:
            l, fl = m, fm
    return (l+r)/2


def quartic(T, delta):
    return decompose(T, J, delta)["a4"]


def slope(T, delta, step):
    """All partials are taken at the same point, not along the root."""
    plus = decompose(T, J, delta+step)
    minus = decompose(T, J, delta-step)
    dt = (quartic(T+step, delta)-quartic(T-step, delta))/(2*step)
    if dt <= 0:
        raise ArithmeticError("not a regular upper root")
    partials = {key: (plus[key]-minus[key])/(2*step) for key in TERMS}
    out = dict(a4_T=dt, **{"slope_"+k: -v/dt for k,v in partials.items()})
    # log |tail| partials at fixed T (delta>0).
    if delta > step:
        def factors(p):
            z = p["p_plus"]
            return {"population":z*(1-z), "contrast":(p["m_plus"]-p["m_minus"])**2,
                    "range":1/(1-p["rho"])}
        f,g = factors(plus),factors(minus)
        out.update({"dlog_"+k: math.log(f[k]/g[k])/(2*step) for k in f})
    return out


def peak(step):
    # Nested bisection on two independent signs: a4_T>0, a4_DeltaDelta>0.
    def dd(T, d):
        return (quartic(T,d+step)-quartic(T,d-step))/(2*step)

    T, d = .25747, .213
    for _ in range(4):
        d = root(lambda x: dd(T,x), .19,.24)
        T = root(lambda y: quartic(y,d), .25,.265)
    z = decompose(T,J,d)
    data = slope(T,d,step)
    d2 = (quartic(T,d+step)+quartic(T,d-step)-2*z["a4"])/step**2
    if d2 <= 0 or abs(dd(T,d)) > 1e-8 or abs(z["a4"])>1e-11:
        raise ArithmeticError("stationarity failed")
    return dict(T=T, delta=d, step=step, a4_dd=d2, curvature_half=d2/(2*data["a4_T"]),
                **z, **data)


def cut(T, d, rmax):
    """Distance-truncated cumulant, a diagnostic only."""
    v = decompose(T,J,d)
    if rmax < 1:
        raise ValueError("include the bond")
    return v["core"]+v["tail"]*(1-v["rho"]**(rmax-1))


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def evaluate():
    from ft_tc_sextic_infinite import infinite_coefficients
    from ft_tc_quartic import infinite_chain
    src = Path(__file__).resolve().parent
    rootdir = src.parents[1]
    archive = rootdir/"results/runs/2026-12-18-ft-tc-bracket-summary/summary.csv"
    with archive.open(encoding="utf8",newline="") as f:
        rows = list(csv.DictReader(f))
    if len(rows)!=7:
        raise ValueError("expected seven reference intervals")
    slopes = []
    for r in rows:
        d = float(r["Delta"])
        T = root(lambda t: quartic(t,d), float(r["T_low_first_order"]),
                 float(r["T_high_continuous"]))
        if abs(T-float(r["T_upper_zero_field"])) > 2e-8:
            raise ArithmeticError("reference root mismatch")
        slopes.append(dict(T=T, delta=d, **decompose(T,J,d), **slope(T,d,1e-5)))
    peaks = [peak(h) for h in (2e-4,1e-4,5e-5)]
    top = peaks[-1]
    if max(abs(p["delta"]-top["delta"]) for p in peaks)>1e-6:
        raise ArithmeticError("peak step sensitivity")
    fold = []
    for T in (.255,.257,top["T"]-1e-4,top["T"]-1e-5,top["T"]-1e-6):
        a = root(lambda d: quartic(T,d),.15,top["delta"])
        b = root(lambda d: quartic(T,d),top["delta"],.30)
        width = 2*math.sqrt((top["T"]-T)/top["curvature_half"])
        fold.append(dict(T=T, left=a, right=b, width=b-a, quadratic_width=width,
                         ratio=(b-a)/width))
    profile = []
    for n in range(81):
        d = n/200
        profile.append(dict(delta=d, **decompose(.255,J,d)))
    checks = []
    for T,d in [(.255,d) for d in (.15,.2,.25,.3)]+[(top["T"],top["delta"])]+[
            (p["T"],p["delta"]) for p in slopes]:
        other = infinite_coefficients(T,J,d)
        v = decompose(T,J,d)
        delta4 = abs(other["a4"]-v["a4"])
        err2 = abs(infinite_chain(T,J,d)["a4"]-v["a4"])
        if max(delta4,err2) > 1e-8 or other["a6"] <= 0:
            raise ArithmeticError(f"cross-check failed at {T},{d}: {delta4}, {err2}")
        checks.append(dict(T=T,delta=d,err_16=delta4,err_2=err2,a6=other["a6"]))
    distances = [dict(delta=d, values=[cut(.255,d,r) for r in range(1,11)])
                 for d in (.15,.20,.25,.30)]
    return dict(model=dict(J=J,omega=1,h_over_g_phi=4,profile_T=.255), seed=None,
                inputs={archive.name:digest(archive)},
                source={p.name:digest(p) for p in (Path(__file__), src/"ft_tc_quartic.py",
                        src/"ft_tc_landau_paths.py",src/"ft_tc_sextic_infinite.py")},
                base_commit=subprocess.check_output(["git","rev-parse","HEAD"],cwd=rootdir,
                                                     text=True).strip(),
                python=sys.version.split()[0], numpy=np.__version__,
                slopes=slopes,peak_checks=peaks,fold=fold,profile=profile,
                distance_cutoff=distances,cross_checks=checks)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    out = ap.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    data = evaluate()
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x",encoding="utf-8",newline="\n") as f:
        json.dump(data,f,indent=2,allow_nan=False)
        f.write("\n")
    print(data["peak_checks"][-1])
    print(data["fold"])
    for r in data["distance_cutoff"]:
        print(r)
    print("max error",max(max(x["err_2"],x["err_16"]) for x in data["cross_checks"]))


if __name__ == "__main__":
    main()
