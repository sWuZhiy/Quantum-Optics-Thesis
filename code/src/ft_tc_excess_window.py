"""Differentiate the two peak heights and prove a common temperature window."""
import argparse
from pathlib import Path

from ft_tc_excess_optimum import (NAMES, BASE, BAND, Anchored, Narrow, Slope, I,
    fmt, point, box, mid, verified, demand, intersect, pair, provenance, write)
from ft_tc_excess_near import partials
from ft_tc_excess_zero import continuous, SOURCES
from ft_tc_excess_drift import hull, contiguous

CODE = tuple(dict.fromkeys((*NAMES,*SOURCES,"excess_zero","excess_drift","excess_window")))
REGION = box([".13415",".13450"])
# At least 65% of both peaks throughout this temperature interval.
WINDOW = box([".1342",".13460"])
KEEP = point(".65")


def check(family,r,proof):
    d = box(r["delta"])
    z = {k:box(v) for k,v in r["arc"].items()}
    b = box(proof["delta"])
    demand(b.lo<=d.lo<d.hi<=b.hi,"d support")
    dp0 = box(proof["dP0"])
    dk = z["P_max_d"]-dp0
    demand(dk.lo>0,"slope of optical increment")
    c,w = Narrow(family,d),Slope(family,d)
    region = I(min(REGION.lo,WINDOW.lo),max(REGION.hi,WINDOW.hi))
    demand(z["T_P"].hi<region.lo<region.hi<z["T_Q"].lo,"between peaks")
    y = partials(c,w,region)
    # First show positive derivatives of the two tests at a fixed retention floor.
    e = y["P_d"]-dp0
    dA = e-KEEP*dk
    dB = y["Q_d"]-KEEP*z["Q_max_d"]
    demand(min(dA.lo,dB.lo)>0,"common window")
    return dict(delta=d.pair(),**pair(dict(dK=dk,dE=e,dP_margin=dA,dQ_margin=dB,
        Qd=y["Q_d"],Qmd=z["Q_max_d"],Qm=z["Q_max"],Pt=y["Pt"],Qt=y["Qt"])))


def control(record,base):
    k,q = box(base["thermal_peak"]),box(base["Q_max"])
    # K increases and Q_max decreases throughout. Bound partial derivatives for any
    # chosen retained fraction c in [KEEP,1], which need not solve the balance.
    higher = dict(dP=[],dQ=[],balance=[])
    for v in record:
        dp = box(v["dE"])-box(v["dK"])
        dq = box(v["dQ_margin"])
        demand(dp.lo>0 and dq.lo>0,"retention directions")
        higher["dP"].append(dp)
        higher["dQ"].append(dq)
        diff = dq/q-box(v["dP_margin"])/k
        demand(diff.lo>0,"crossing slope "+str(diff.pair()))
        higher["balance"].append(diff)
    return pair({a:hull(v) for a,v in higher.items()})


def run():
    family = Anchored()
    files = [BASE/("near/"+a+".json") for a in ("optimum","drift")]
    op,dd = map(verified,files)
    demand(op["passed"] and dd["passed"] and op["delta"]==dd["delta"]==BAND.pair(),"range")
    info = provenance(CODE,[*family.files,*files])
    left, = [v for v in op["rows"] if point(v["delta"]).lo==BAND.lo]
    cuts = [BAND.lo+(BAND.hi-BAND.lo)*i//4 for i in range(5)]
    rows,proofs = [],[]
    for a,b in zip(cuts,cuts[1:]):
        p = continuous(fmt(a),fmt(b),".01")
        proofs.append(p)
        for cell in dd["cells"]:
            if a<=box(cell["delta"]).lo<b:
                rows.append(check(family,cell,p))
        print(fmt(b),len(rows),flush=True)
    contiguous(rows,"delta",BAND.lo,BAND.hi)
    bounds = pair({k:hull([box(r[k]) for r in rows]) for k in
                     ("dK","dP_margin","dQ_margin","dE","Pt","Qt")})
    c = Narrow(family,I(BAND.lo))
    a,b = [c.arc(I(t)) for t in (WINDOW.lo,WINDOW.hi)]
    f = (b["P"]-box(left["P0"]))/box(left["thermal_peak"])
    g = a["Q"]/box(left["Q_max"])
    demand(min(f.lo,g.lo)>KEEP.hi,"guaranteed fraction "+str((f.pair(),g.pair())))
    extra = control(rows,left)
    for edge in [BAND.lo,BAND.hi]:
        ref, = [v for v in op["rows"] if point(v["delta"]).lo==edge]
        temp = box(ref["T_thermal"])
        demand(REGION.lo<temp.lo<temp.hi<REGION.hi,"trapping strip")
    demand(info==provenance(CODE,[*family.files,*files]),"source drift")
    return dict(**info,passed=True,delta=BAND.pair(),subsets=proofs,cells=rows,
                bounds=bounds,extra=extra,window=WINDOW.pair(),T=REGION.pair(),
                left_cold_B=g.pair(),left_warm_A=f.pair(),keep=fmt(KEEP.lo),
                scope="Thermodynamic jumps only. The onset coupling must be retuned.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
