"""Sign, uniqueness and slope of the photon excess with both maxima moving."""
import argparse
from pathlib import Path

from ft_tc_excess_optimum import (NAMES, BASE, BAND, FOCUS, Anchored, arclocations, I,
    fmt, pair, mid, box, point, verified, demand, intersect, provenance, write)
from ft_tc_rectangle import contiguous


def cell(family,d,slope):
    z = arclocations(family,d)
    r = z["P_j_d"]-slope
    dt = z["T_Q_d"]-z["T_P_d"]
    h = z["P_max_d"]-slope
    demand(min(r.lo,z["T_P_d"].lo,-z["T_Q_d"].hi,-z["P_max_d"].hi,
               -z["Q_max_d"].hi,-z["T_j_d"].hi)>0,"peak slopes")
    return dict(delta=d.pair(),arc=pair(z),dExcess=r.pair(),dGap=dt.pair(),
                dThermalPeak=h.pair())


def partition(family,span,slope,n):
    def solve(a,b,depth=0):
        try:
            return [cell(family,I(a,b),slope)]
        except ArithmeticError:
            if depth>=5:
                raise
            m = (a+b)//2
            return solve(a,m,depth+1)+solve(m,b,depth+1)
    edges = [span.lo+(span.hi-span.lo)*i//n for i in range(n+1)]
    rows = []
    for i,(a,b) in enumerate(zip(edges,edges[1:])):
        rows.extend(solve(a,b))
        if i%5==0:
            print(fmt(a),len(rows),flush=True)
    contiguous(rows,"delta",span.lo,span.hi)
    return rows


def hull(values):
    return I(min(z.lo for z in values),max(z.hi for z in values))


def run():
    family = Anchored()
    files = [BASE/"near/optimum.json",BASE/"zero/zero.json"]
    doc,zero = map(verified,files)
    demand(doc["passed"] and zero["passed"] and doc["delta"]==zero["band"]["delta"]==BAND.pair()
           and zero["focus"]["delta"]==FOCUS.pair(),"domain")
    info = provenance((*NAMES,"excess_drift"),[*family.files,*files])
    left,right = [next(v for v in doc["rows"] if point(v["delta"]).lo==point(d).lo)
                  for d in (".397992",".397993")]
    demand(box(left["excess"]).hi<0<box(right["excess"]).lo,"bracket")
    x = point(right["delta"])
    f = box(right["excess"])
    bracket = I(point(left["delta"]).lo,x.hi)
    checks = []
    for i in range(3):
        z = cell(family,bracket,box(zero["focus"]["dP0"]))
        bracket = intersect(bracket,x-f/box(z["dExcess"]))
        checks.append(dict(enclosure=bracket.pair(),**z))
        # The mean value segment still needs to include the anchor x.
        bracket = I(bracket.lo,x.hi)
    narrow = box(checks[-1]["enclosure"])
    d = arclocations(family,narrow)
    # Pull back from the high-side marker using the whole segment derivative.
    j = box(right["T_j"])+(narrow-x)*box(checks[-1]["arc"]["T_j_d"])
    t = intersect(d["T_j"],j)
    rows = partition(family,BAND,box(zero["band"]["dP0"]),20)
    slopes = {k:hull([box(r[k]) for r in rows]).pair()
              for k in ("dGap","dExcess","dThermalPeak")}
    demand(info==provenance((*NAMES,"excess_drift"),[*family.files,*files]),"source drift")
    return dict(**info,passed=True,delta=BAND.pair(),cells=rows,bounds=slopes,
           crossing=dict(delta=narrow.pair(),T=t.pair(),g=d["g_j"].pair(),checks=checks),
           scope="Unique zero on this field interval only, equal absolute peak fractions.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
