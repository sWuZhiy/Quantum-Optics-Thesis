"""Blind localization of the reference coupling before the two-sided protocol.

Center the two requested settings using only fresh quadrature measurements.
The input record is used for certification and offsets, not as a search oracle.
"""
import argparse
from fractions import Fraction
from math import isfinite
from pathlib import Path
from typing import NamedTuple

from ft_tc_enclosure import I, ONE, S, fmt
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, power, pm, provenance
from ft_tc_upper_join import verified


class Design(NamedTuple):
    left: str
    right: str
    threshold: str
    pad: str
    g_error: str
    T_error: str
    steps: int
    N: int


PLANS = {
    ".05": {
        "peak": Design(".5476",".5478",".006","9e-12","1e-12","1e-10",27,8*10**15),
        "0.3995": Design(".5473",".5478",".014","2.5e-10","2e-11","5e-9",23,5*10**13),
        "0.3985": Design(".5473",".5478",".0215","1.15e-9","1e-10","3e-8",21,5*10**12),
    },
    ".02": {
        "peak": Design(".5476",".5478",".006","3.5e-12","4e-13","4e-11",29,22*10**15),
        "0.3995": Design(".5473",".5478",".014","9e-11","1e-11","2e-9",24,15*10**13),
        "0.3985": Design(".5473",".5478",".0215","4e-10","4e-11","1e-8",23,15*10**12),
    },
}
GAIN = point(".005")
BLUR = point(".0001")
SOURCES = ("deep_center","enclosure","global_report","open_trace","low_peaks",
           "upper_join","scale_field","bridge_thermal")


def locate(measure,plan):
    """Inputs are the readout callback and design only. No true g is supplied."""
    l,r,p,h = map(Fraction,(plan.left,plan.right,plan.pad,plan.threshold))
    for _ in range(plan.steps):
        m = (l+r)/2
        y = measure(m)
        if not isfinite(y):
            raise ValueError("missing outcome")
        if abs(y)>h:
            r = m+p
        else:
            l = m-p
    return l,r


def requests(measure,plan,offset):
    """The two probes need fresh measurements with the sides calibration."""
    l,r = locate(measure,plan)
    return (l+r)/2-Fraction(offset),(l+r)/2+Fraction(offset)


def certify(case,key,plan):
    target = case["targets"][key]
    z = target["settings"]
    t,g,x,cut,B,rt,cap,gap,tail = (box(case["bounds"][k]) for k in
        ("t","g","x","cut","c","rt","cap","gap","tail_t"))
    center,nominal,half,thalf,offset = (box(z[k]) for k in
        ("center","T","half_width","T_half_width","offset"))
    p,dg,dt,q = map(point,(plan.pad,plan.g_error,plan.T_error,plan.threshold))
    bracket = box([plan.left,plan.right])
    gr = bracket+pm(dg)
    n = plan.N
    actual = nominal+pm(dt)
    # The unknown reference T and g need not equal their stored midpoints.
    drift = dt+I((nominal-t).mag())
    shift = I((center-g).mag())
    radius = p+(point(plan.right)-point(plan.left))/2**(plan.steps+1)
    spare = half-(radius+shift+dg)
    demand(n>=max(target["N"],10**6) and plan.steps>0 and gr.lo>0 and
           bracket.lo<g.lo<=g.hi<bracket.hi and bracket.hi-bracket.lo>2*p.hi and
           offset.lo==offset.hi and half.hi<offset.lo and spare.lo>0,"g placement")
    for j,name in ((-1,"g_lo"),(1,"g_hi")):
        allowed = box(z[name])
        probes = g+j*offset+pm(radius+dg)
        demand(allowed.lo<probes.lo<=probes.hi<allowed.hi,"direct side inclusion")
    demand(nominal.lo==nominal.hi and dt.hi<=thalf.lo and drift.hi<=cap.lo and
           actual.lo>S//10 and actual.hi<14*S//100 and gap.lo>0 and
           0<=tail.hi<=rt.hi,"thermal budget")
    # At fixed T0, D0>=0. Temperature drift changes xR by at most
    # drift*rt*|x-x0| relative to the reference well on the local domain.
    w = I(((p-dg)/(8*power(I(gr.hi),3))-drift*I(rt.hi)).lo)
    hc = 4*I(gr.lo)*(q/(1+GAIN)-BLUR)
    hh = 4*I(gr.hi)*(q/(1-GAIN)+BLUR)
    xmax = power(x.sqrt()+(actual/n).sqrt(),2)
    demand(hc.lo>0 and w.lo>0 and (ONE/(16*gr*gr)).hi<S and
           (hh*hh).hi<x.lo and xmax.hi<cut.lo and B.lo>0 and
           (2*B*xmax*xmax).hi<S,"well neighborhoods")
    low = w*hc*hc/actual
    high = w*(x-hh*hh)/actual
    smear = 4*actual*BLUR*BLUR
    demand(min(n*low.lo,n*high.lo,(n*smear-ONE/(2*actual)).lo)>=56*S,"power")
    gt = (ONE/(2*actual)).exp()*(1+point("1e-20"))
    e = power(point("-28").exp(),2)
    pc = e*(2+3*gt/w.sqrt())
    ph = e*(2+6*gt*hh*(n/actual).sqrt())
    failure = I(max(pc.hi,ph.hi))*plan.steps
    return dict(delta=case["delta"],tag=case["tag"],plan=plan._asdict(),
                temperature=fmt(nominal.lo),offset=fmt(offset.lo),failure=fmt(failure.hi),
                **pair(dict(g_radius=radius,g_reference_shift=shift,spare=spare,
                            T_drift=drift,w=w,H_min=hc,H_max=hh,rate_low=low,
                            rate_high=high,rate_smear=smear,low=I(pc.hi),high=I(ph.hi))))


def run(folder):
    path = folder/"sides.json"
    data = verified(path)
    demand(data["passed"] and [(q["delta"],q["tag"]) for q in data["cases"]]==
           [(d,k) for d in ("0.40005","0.4001") for k in ("P","Q")]+
           [(d,"fixed_T") for d in ("0.3995","0.3985")],"inputs")
    groups = {}
    total = point(data["sampling"]["any_error"])
    for key,plans in PLANS.items():
        rows = [certify(row,key,plans[row["delta"] if row["tag"]=="fixed_T" else "peak"])
                for row in data["cases"]]
        err = sum((point(u["failure"]) for u in rows),I(0))
        total += err
        groups[key] = dict(rows=rows,shots=sum(v["plan"]["steps"] for v in rows),
                           failure=fmt(err.hi))
    demand(total.hi<point("1e-6").lo,"combined confidence")
    return dict(**provenance(SOURCES,[path]),passed=True,groups=groups,
                gain=fmt(GAIN.hi),blur=fmt(BLUR.hi),with_sides_failure=fmt(total.hi),
                scope="Known station temperatures and prescribed offsets. Fresh equilibrium samples.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.input.resolve())
    print(result["with_sides_failure"])
    write(args.output,result)
