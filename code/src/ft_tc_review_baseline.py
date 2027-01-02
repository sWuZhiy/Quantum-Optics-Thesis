"""Enclose all zero-temperature coexistence jumps and the thermal excess at .398."""
import argparse
from fractions import Fraction as F
from pathlib import Path

from ft_tc_crossing_strip_low_direct import Direct, box, point, verified, ALL
from ft_tc_strong_cold import (COLD, ground, inertia, polynomial, interval, demand,
                               I, provenance, write)
from ft_tc_global_report import ROOT

DIRECT = ROOT/"results/runs/2027-01-02-ft-tc-crossing/strip/low-direct.json"
PEAKS = DIRECT.with_name("low-peaks.json")
SOURCES = tuple(dict.fromkeys((*COLD,*ALL,"review_baseline")))
# Fixed witnesses. No proximity to a particular floating-point optimum required.
SEEDS = ((".398",".0051305959"),(".395",".0127804296"),(".39",".0254068877"))


def sign_changes(poly):
    nz = [v>0 for v in poly if v]
    return sum(a != b for a,b in zip(nz,nz[1:]))


def value(poly,t):
    """Clear all denominators with a positive factor."""
    a,b = t.numerator,t.denominator
    step = 1
    total = 0
    for c in reversed(poly):
        total = a*total + step*c
        step *= b
    return total


def endpoints(poly,x):
    demand(poly[0]==0 and poly[1]>0 and poly[-1]>0 and sign_changes(poly)==2,
           "positive roots")
    demand(value(poly,x)<0, "interior")
    outer = []
    for test in (x/2, 3*x/2):
        demand(value(poly,test)>0, "outer sign")
        left, right = x, test
        for _ in range(36):
            m = (left+right)/2
            if value(poly,m)>0:
                right = m
            else:
                left = m
        a = (right*10**12)//1
        v = F(a+int(test>x),10**12)
        demand(value(poly,v)>0, "outward endpoint")
        outer.append(v)
    demand(0<outer[0]<x<outer[1], "bracket order")
    return outer


def enclose(d, trial, n=8):
    d,x = F(d),F(trial)
    first = ground(n-1,x,23,delta=d)
    second = ground(n,x,23,delta=d)
    lower = (first[0]-second[1])/x
    m = F(lower*10**19//1,10**19)
    demand(m > 1/(4*(F(".8")+d)), "beats the local threshold")
    poly = polynomial(n,0,-n*m,True,delta=d)
    a,b = endpoints(poly,x)
    # Pressure monotonicity and the periodic upper bound at b.
    high = m*b + F(1,10**14)
    demand(inertia(n,b,-n*high,True,delta=d)==0, "ring upper bound")
    price = interval(m)
    p0 = I(interval(a*m).lo,interval(high).hi)
    return dict(delta=interval(d).pair(), n=n, trial=str(x), price=str(m),
                ground=[[str(q) for q in v] for v in (first,second)],
                determinant=poly, dimension=len(poly)-1,
                x=[str(a),str(b)], P0=p0.pair(), gain=price.pair())


def crossing(curve,p0,pm,qm,threshold,span):
    """Cover the temperature where either excess or retained-fraction gap vanishes."""
    def evaluate(t):
        y = curve.arc(interval(t))
        gap = y["P"]-p0
        if not threshold:
            gap = gap-(pm-p0)*y["Q"]/qm
        return gap, y
    l,r = map(F,span)
    demand(evaluate(l)[0].lo>0>evaluate(r)[0].hi, "crossing")
    out = []
    for side in (1,-1):
        a,b = (l,r) if side==1 else (r,l)
        for _ in range(22):
            mid = (a+b)/2
            if evaluate(mid)[0].sign()==side:
                a = mid
            else:
                b = mid
        gap, y = evaluate(a)
        demand(gap.sign()==side and y["Pt"].hi<0<y["Qt"].lo, "local orientation")
        out.append(dict(T=interval(a).pair(), B=(y["Q"]/qm).pair(),
                        gap=gap.pair(), g=y["g"].pair()))
    # Q is increasing and g is decreasing between the peaks.
    lower,upper = out
    return dict(T=[lower["T"][0],upper["T"][1]], B=[lower["B"][0],upper["B"][1]],
                g=[upper["g"][0],lower["g"][1]], checks=out)


def temperature(doc,row):
    demand(doc["delta"]==row["delta"][0]=="0.398", "anchor")
    curve = Direct([[box(w) for w in line] for line in doc["curves"]])
    p0 = box(row["P0"])
    pm,qm = (box(doc["values"]["peak_"+k]) for k in ("P","Q"))
    excess = pm-p0
    delta = box(doc["joint"]["P"])-p0
    demand(0<delta.lo<delta.hi<excess.lo, "absolute crossing above baseline")
    limit = crossing(curve,p0,pm,qm,True,(".14",".141"))
    lift = crossing(curve,p0,pm,qm,False,(".13",".135"))
    demand(box(lift["T"]).hi<box(doc["joint"]["T"]).lo and
           box(doc["joint"]["T"]).hi<box(limit["T"]).lo and
           box(doc["values"]["T_P"]).hi<point(".13").lo and
           point(".141").hi<box(doc["values"]["T_Q"]).lo, "thermal order")
    return dict(P_gain=excess.pair(),joint_gain=delta.pair(),
                joint_thermal=(delta/excess).pair(), joint_absolute=doc["joint"]["relative"],
                maximum_thermal=lift, last_above_baseline=limit)


def run():
    doc = verified(DIRECT)
    demand(doc["passed"] and verified(PEAKS)["passed"], "global peak inputs")
    rows = []
    for d,x in SEEDS:
        v = enclose(d,x)
        print(d,v["P0"],flush=True)
        rows.append(v)
    section = temperature(doc,rows[0])
    return dict(**provenance(SOURCES,[DIRECT,PEAKS]),passed=True,rows=rows,anchor=section,
                scope="All T=0 maximizers. Thermal comparison at .398 only, "
                      "conditional on the existing coexistence and peak certificates.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    args = p.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
