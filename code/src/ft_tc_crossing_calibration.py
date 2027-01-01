"""Explicit open neighborhoods retaining both quadrature cumulant signs.

Bounds use separate convexity in beta and log(Delta), and positive spin
paths in the force basis. No refit of the central pressure or Binder data.
"""
import argparse
from functools import lru_cache
from math import log
from pathlib import Path

from ft_tc_crossing_fredholm import (
    I,S,ONE,ZERO,pt,mid,upper,lower,fmt,exp,power,zero,demand,SOURCES,
)
from ft_tc_upper_join import verified,box
from ft_tc_global_report import write
from ft_tc_scale_field import provenance

CODE=(*SOURCES,"upper_join","crossing_calibration")
DELTA=pt(".04482")
G=pt(".427")
M=1/(16*G*G)
COLD=pt(".16")
HOT=pt(".214")
RADIUS=pt(".001")


def log_bound(x):
    """Return a rational strict upper bound, checking by outward exponential."""
    demand(x.lo>0,"log argument")
    guide=round(log(x.hi/S)*10**12)
    q=I((guide+2)*(S//10**12))
    demand(exp(q).lo>x.hi,"log certificate")
    return q


def variance(beta):
    u=exp(-beta)
    return (1+u)/(1-u)


def atom(beta,anchor):
    # Vacuum lower bound, heat-kernel upper bound with the all-T slack.
    z=zero(beta,DELTA)[0]
    A=exp(pt(".7")*beta)/(beta*(1-anchor/M).sqrt())
    demand(z.lo>S and A.lo>S,"normal phase brackets")
    return z,A


@lru_cache(maxsize=100)
def thermal(n,temperature,anchor_raw):
    beta=1/pt(temperature)
    anchor=I(anchor_raw)
    center,_=atom(beta,anchor)
    options=[]
    for i in range(1,61):
        s=pt(".1")*i
        if (beta-s).lo<=S:break
        l,a=atom(beta-s,anchor)
        h,b=atom(beta+s,anchor)
        common=log_bound(l*h/(center*center))
        cap=log_bound(4*n*G*G+variance(beta-s))
        rate=(2*n*common+2*log_bound(a*b)+4*cap)/s
        options.append((upper(rate),s))
    return min(options,key=lambda v:v[0].hi)


@lru_cache(maxsize=200)
def longitudinal(n,beta_max,delta_max):
    u=2*log_bound(1+4*n*G*G)
    options=[]
    for i in range(1,41):
        s=pt(".05")*i
        h=n*I(beta_max)*I(delta_max)*(exp(s)-1)
        options.append((upper((u+h)/s),s))
    return min(options,key=lambda v:v[0].hi)


def stability(n,T,anchor):
    temperature=pt(T)
    vmax=1/(temperature-RADIUS) if temperature.lo==HOT.lo else 1/temperature
    b,s=thermal(n,T,anchor.hi)
    d,v=longitudinal(n,vmax.hi,(DELTA+RADIUS).hi)
    g=(4*n*vmax*G*G+4)/(G-RADIUS)
    d=d/DELTA
    tr=upper(vmax*vmax)
    demand((tr*RADIUS).hi<s.lo,"thermal chord")
    out=[upper(q) for q in (b*tr,d,g)]
    demand(min(a.lo for a in out)>0,"nonnegative rates")
    return out,s,v


def margins(n,T,u,anchor):
    rates,s,v=stability(n,T,anchor)
    # R=1-U>0. Endpoint giving the weakest sign fixes the guaranteed radius.
    direction=u.sign()
    demand(direction and u.hi<S,"base sign")
    alpha=1-u
    slack=-log_bound(alpha) if direction>0 else -log_bound(1/alpha)
    demand(slack.lo>0,"log margin")
    # Store conservative inward-rounded radii. A symmetric cost ball is
    # combined with one-sided restrictions on T_low, Delta and g.
    radii=[]
    for rate in [*rates,sum(rates)]:
        raw=min((slack/rate).lo,RADIUS.lo)
        radius=I((raw*10**8//S)*(S//10**8))
        demand(radius.lo>0 and (rate*radius).hi<slack.lo,"perturbation budget")
        radii.append(radius)
    box1=radii[-1]
    h=sum(rates)*box1
    bounds=ONE-alpha*I(exp(-h).lo,exp(h).hi)
    demand(bounds.sign()==direction,"confirmed sign")
    return dict(n=n,T=T,U=u.pair(),U_enclosed=bounds.pair(),
            rates=[fmt(z.hi) for z in rates],margin=fmt(slack.lo),
            thermal_chord=s.pair(),longitudinal_chord=v.pair(),
            single=[fmt(z.lo) for z in radii[:-1]],common=fmt(box1.lo))

def run(rounded,thermal_band,thermal_guard,fold):
    files=[rounded,thermal_band,thermal_guard,fold]
    raw=verified(rounded)
    anchor=box(verified(fold)["constants"]["alpha"])
    warm=verified(thermal_band)
    demand(verified(thermal_guard)["passed"] and warm["passed"] and raw["passed"]
           and warm["cost"]==M.pair() and warm["delta"]==DELTA.pair()
           and warm["upper_beta"]==fmt(pt("6.25").lo) and DELTA.lo>box(verified(fold)["delta"]).hi
           and raw["task"]=="rounded","normal band and rounded rates")
    rows=[]
    for sample in raw["rows"]:
        n=sample["N"]
        for label,T in (("cold",".16"),("hot",".214")):
            d=sample[label]
            demand(d["T"]==pt(T).pair() and d["delta"]==DELTA.pair() and
                   d["g"]==G.pair() and d["N"]==n and d["kind"]=="rounded","central input")
            result=margins(n,T,box(d["proof"]["U"]),anchor)
            print(n,T,result["single"],result["common"],flush=True)
            rows.append(result)
    common=min(pt(r["common"]).lo for r in rows)
    return dict(**provenance(CODE,files),passed=True,inputs=["T","Delta","g"],
             d=DELTA.pair(),g=G.pair(),max_perturbation=fmt(RADIUS.lo),
             common=fmt(common),data=rows,
             scope="Increase Delta, decrease g, increase T=.16 or vary T=.214 either way. "
                   "Separate systematics of ideal raw quantum cumulants, no finite record error.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("rounded","band","guard","fold","output"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    if a.output.exists():raise FileExistsError(a.output)
    write(a.output,run(a.rounded.resolve(),a.band.resolve(),a.guard.resolve(),a.fold.resolve()))
