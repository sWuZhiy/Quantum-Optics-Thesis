"""Certify fixed-temperature photon jumps away from the continuous strip."""
import argparse
from functools import lru_cache
import json
from math import factorial
from pathlib import Path

from ft_tc_crossing_fredholm import (Fredholm, Rat, I, S, ZERO, ONE, pt, frac, fmt,
    upper, lower, demand, power, exp, tail, taylor_exp, inputs, weights, SOURCES)
from ft_tc_crossing_levels import positive, value, separation
from ft_tc_crossing_moments import make
from ft_tc_review_baseline import DIRECT
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified
from ft_tc_global_report import write

TRACES = DIRECT.parents[1]/"moments/traces"
CODE = (*SOURCES,"upper_join","crossing_levels","review_baseline","review_witness")
ORDER,DEPTH,N,DEN = 58,230,6,2000
CUT,END = pt(".10"),pt("1.5")
STATIONS = (
    (".398",".125",".005774053","above"),
    (".398",".1475",".004150761","below"),
    (".395",".125",".013394237","above"),
    (".395",".1575",".008970109","below"),
    (".39",".1225",".025977668","above"),
    (".39",".165",".017757942","below"),
)


@lru_cache(maxsize=3)
def powers(delta):
    """Tr[(-2000 H)^p] by even transverse powers on a six-site ring."""
    rows,diag = make(N,ORDER,0)
    c = DEN*delta/2
    demand(c.denominator==1, "longitudinal grid")
    rows = [(a*(DEN//5)+int(c)*s,*links) for a,s,*links in rows]
    v = [0]*(len(rows)+1)
    for i,_ in diag:
        v[i] = 1
    arr = []
    for p in range(DEPTH+1):
        if p:
            v = [d*v[i]+(DEN//2)*(v[a]+v[b]+v[c]+v[e]+v[f]+v[g]+v[h]+v[j])
                 for i,(d,a,b,c,e,f,g,h,j) in enumerate(rows)]
            v.append(0)
        arr.append([sum(mult*v[i+k] for i,mult in diag) for k in range(ORDER+1)])
    demand(arr[0][0]==2**N and arr[2][1]==N*2**(N-2)*DEN**2 and
           arr[2][0]==DEN**2*2**N*N*(Rat(1,25)+delta**2/4),"second powers")
    return arr


def far(z,m):
    """Six-site difference bound. Drop positive exponential contributions above order 59."""
    tab = powers(z.delta)
    den, (w,) = weights(Rat(5,DEN)/z.t, DEPTH, 0)
    exponent = N*z.b*m
    terms = taylor_exp(exponent,ORDER+1)
    norm = power(z.lam,N)
    a = N*z.b*(ONE/5+z.d/2)
    c = N*z.b/2
    for k in range(1,ORDER+1):
        num = sum(tab[j][k]*w[j] for j in range(2*k,DEPTH+1))*S
        count = I(num//den,-(-num//den))
        err = (1<<N)*power(c,2*k)*tail(upper(a),DEPTH+1-2*k)/factorial(2*k)
        bound = (count+I(0,err.hi))/norm
        terms[k] -= bound
        if k<=z.order:
            demand(not (bound-z.z[N-1][0][k]).sign(),"overlap")
    k = ORDER+1
    ratio = c*c*END/((2*k+1)*(2*k+2))
    demand(ratio.hi<S and (16*m*m*END).lo>S,"remote cutoff")
    # Divide by the integer factorial before taking a fixed-point reciprocal.
    err = (1<<N)*exp(a)*power(c,2*k)/factorial(2*k)/norm/(1-ratio)
    terms[k] -= upper(err)
    return dict(leaves=positive(list(map(lower,terms[1:])),CUT,END),
                highest_error=fmt(err.hi),overlap=z.order)


def compare(spec,base):
    d,t,trial,side = spec
    z = Fredholm(TRACES,d,t,"strong",8,0)
    x = pt(trial)
    seed = ONE/5
    # Compute the exact gain at one nonzero trial rather than optimizing a fit.
    eval_m = seed-value(z,seed,x)/x
    pad = pt("1e-14")
    low, high = lower(eval_m)-pad, upper(eval_m)+pad
    demand(low.lo>0 and high.hi>low.lo,"threshold")
    gap = separation(z,low,ZERO,CUT,ZERO)
    guard = far(z,low)
    co = list(map(lower,z.bracket(low,CUT)))
    reach = pt(".000014") if d==".39" and t==".1225" else pt(".000002")
    a,b = x-reach,x+reach
    leaves = (positive(co,ZERO,a),positive(co,b,CUT))
    full = positive(list(map(lower,z.bracket(high,CUT))),ZERO,CUT)
    p = I((a*low).lo,(b*high).hi)
    ref, = [r for r in base if Rat(r["delta"][0])==Rat(d)]
    p0 = I(pt(ref["P0"][0]).lo,pt(ref["P0"][1]).hi)
    gain = p-p0
    demand(gain.sign()==(1 if side=="above" else -1),"thermal excess")
    return dict(delta=d,T=t,x_trial=trial,trial_gain=eval_m.pair(),
                M=[fmt(low.lo),fmt(high.hi)],x=[fmt(a.lo),fmt(b.hi)],
                P=p.pair(),P0=p0.pair(),excess=gain.pair(),gap=gap.pair(),
                leaves=leaves,upper_leaves=full,far=guard)


def run(baseline):
    source = verified(baseline)
    demand(source["passed"],"baseline")
    rows = []
    for s in STATIONS:
        v = compare(s,source["rows"])
        print(s,v["excess"],flush=True)
        rows.append(v)
    return dict(**provenance(CODE,[baseline,*inputs(TRACES,"strong",8)]),
                passed=True,rows=rows,order=ORDER,depth=DEPTH,n=N,
                cut=CUT.pair(),end=END.pair(),
                scope="All field maximizers at the tabulated temperatures only.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--baseline",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args = p.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run(args.baseline.resolve()))
