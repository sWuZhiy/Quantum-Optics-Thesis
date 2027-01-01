"""True Binder signs across a nonzero detuning interval with one well."""
import argparse
from pathlib import Path
from math import factorial

from ft_tc_crossing_binder import generate,at
from ft_tc_crossing_readout import bound,constants,spectral,box
from ft_tc_crossing_monotone import (
    FILES,Domain,REGION,CHART,FOLD,I,S,ONE,ZERO,pt,mid,pm,fmt,demand,
    MAXEPS,RHOHI,RHOLO,write,provenance
)
from ft_tc_upper_join import verified

CODES=(*FILES,"crossing_detune")
ORDER=44


def moments(table,q,t):
    # Recurrence from integration by parts in the untilted measure.
    y=[at(row,t)+pm(pt("1e-38")) for row in table]
    for i in range(ORDER):
        y.append(((2*i+1)*y[i]+8*q*t*y[i+2]-2*t*t*y[i+1])/6)
    demand(all(p.lo>0 for p in y),"moment signs")
    return y


def alternating(y,r,j,a):
    v=ZERO
    for i in reversed(range(a+1)):
        v=y[i+j]-v*r/(i+1)
    return v


def tilt(y,lo,hi):
    demand(0<lo.lo<=lo.hi<=hi.lo<=hi.hi and ORDER%2==0,"positive tilt")
    out=[]
    for j in range(3):
        a=alternating(y,hi,j,ORDER-1)
        b=alternating(y,lo,j,ORDER)
        demand(0<a.lo<b.hi,"ordered enclosures")
        out.append(I(a.lo,b.hi))
    return out


def run(limit,monotone):
    region=verified(monotone)
    data=Domain()
    record=verified(limit)
    demand(region["rho"]==[fmt(RHOLO.lo),fmt(RHOHI.hi)] and
           region["eps"]==fmt(MAXEPS.hi) and pt(region["t_max"]).lo>=3*S
           and MAXEPS.lo>=pt("1e-10").hi,"single well coverage")
    _,_,_,k,r,q=constants(data)
    q0=box(record["q"])
    demand(not (q-q0).sign() and (q-mid(q0)).mag()<pt("1e-46").lo,"shared index")
    base=generate(mid(q0).lo)
    intervals=[]
    for t in (ZERO,3*ONE):
        stats=moments(base,q,t)
        scale=data.t/(data.t-t*r*MAXEPS)
        runs=[]
        for i in range(14):
            lo=RHOLO+pt(".05")*i
            hi=lo+pt(".05")
            target=tilt(stats,lo,hi*scale)
            trial=bound(data,10**30,t,target)
            runs.append(dict(rho=[fmt(lo.lo),fmt(hi.hi)],U=trial["U"],
                             static=[z.pair() for z in target],raw=trial["moments"]))
        demand(hi.hi==RHOHI.hi,"tiling")
        u=I(min(box(c["U"]).lo for c in runs),max(box(c["U"]).hi for c in runs))
        print(fmt(t.lo),[float(v) for v in u.pair()],flush=True)
        intervals.append(dict(t=t.pair(),U=u.pair(),cover=runs))
    return dict(**provenance(CODES,[REGION,CHART,FOLD,limit,monotone]),
            passed=True,order=ORDER,spectral=spectral(),temperatures=intervals,
            scope="All N>=10^30, exact Delta*, t=0,3, 0.3<=rho<=1.0. "
                  "Sign for the physical quadrature. Unimodality only for the macroscopic potential.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("limit","monotone","output"):
        p.add_argument("--"+k,type=Path,required=True)
    args=p.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    write(args.output,run(args.limit.resolve(),args.monotone.resolve()))
