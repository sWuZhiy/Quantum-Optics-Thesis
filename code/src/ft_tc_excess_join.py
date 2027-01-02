"""Join small/large fields across temperatures and tighten peak separation."""
import argparse
from fractions import Fraction as F
from pathlib import Path

from ft_tc_excess_lower import (CODE, Anchored, SPAN, Lower, check_station,
    XMAX, CUT, ROOT, S, I, point, fmt, box, scaled, pair, verified,
    provenance, demand, write, contiguous)

BASE = ROOT/"results/runs/2027-01-02-ft-tc-excess"
FILES = ("near/ice","near/cool","near/lower","near/warm",
         "outer/ring395","outer/tail395","outer/bridge","outer/heat",
         "near/mid","near/drift","near/window")
LIGHT = box([".136",".14"])
HEAT = box([".14",".142"])


def compare(c,k,z,t,depth=0):
    y = check_station(c,t)
    if y[k].hi<z.lo:
        return [dict(T=t.pair(),upper=fmt(y[k].hi))]
    demand(depth<10,"unresolved "+str((c.d.pair(),k,t.pair())))
    m = (t.lo+t.hi)//2
    return compare(c,k,z,I(t.lo,m),depth+1)+compare(c,k,z,I(m,t.hi),depth+1)


def refine(family,r):
    c = Lower(family,box(r["delta"]))
    data = dict(delta=c.d.pair())
    for k,t in (("P",LIGHT),("Q",HEAT)):
        rows = compare(c,k,box(r[k][k]),t)
        contiguous(rows,"T",t.lo,t.hi)
        data[k] = rows
    return data


def audit(doc):
    demand(all(o["passed"] for o in doc),"failed input")
    ice,cool,lower,warm,ring,tail,bridge,heat,mid,drift,win = doc
    t = F(0)
    for a in doc[:4]:
        demand(a["delta"]==SPAN.pair() and F(a["T"][0])==t,"temperature seam")
        t = F(a["T"][1])
        contiguous(a["rows"],"delta",SPAN.lo,SPAN.hi)
        if a is ice:
            for r in a["rows"]:
                demand(F(r["P125"][0])>F(r["P_max"]) and F(r["Q150"][0])>F(r["abs_Q_max"])
                       and F(r["trial"]["thermal"])>0,"cold comparison")
        else:
            demand(F(a["x_max"])==F(".03"),"field seam")
            for v,w in zip(a["rows"],lower["rows"],strict=True):
                demand(v["delta"]==w["delta"],"witness cell")
                contiguous(v["cells"],"T",*map(scaled,a["T"]))
                for row in v["cells"]:
                    demand(F(row["Rxx"][1])<0,"curvature")
                    if "caps" in row:
                        demand(max(map(F,row["caps"].values()))<0,"tail comparison")
                    else:
                        demand(F(row["rx_cap"][1])<0,"monotone")
                    if a is not lower or F(row["T"][0])>=F(".14"):
                        demand(F(row["P"][1])<F(w["P"]["P"][0]),"photon")
                    if a is not lower or F(row["T"][1])<=F(".14"):
                        demand(F(row["Q"][1])<F(w["Q"]["Q"][0]),"heat")
    demand(t==F(".175") and F(warm["disks"]["F"][0])>0,"upper quartic")
    for a in (ring,tail):
        demand(a["delta"]==SPAN.pair() and F(a["x_min"])==F(".03")
               and list(map(F,a["T"]))[0]<=F(1,16) and F(a["T"][1])==F(1,6),"tail")
    part = bridge["parts"][0]
    demand(part["delta"]==SPAN.pair() and F(part["x_min"])==F(".03")
           and list(map(F,bridge["T"]))==[F(1,6),F(3,16)],"bridge")
    demand(list(map(F,heat["beta"]))==[0,F(16,3)] and heat["delta"]==["0.39","0.398"],
           "thermal seam")
    demand(drift["delta"]==mid["delta"]==win["delta"]==["0.3975","0.398"]
           and F(mid["windows"]["P"][1])<F(".136")<F(".142")<F(mid["windows"]["Q"][0])
           and F(win["bounds"]["dK"][0])>0 and F(drift["bounds"]["dExcess"][0])>0,
           "upper join")


def run():
    family = Anchored()
    files = [BASE/(k+".json") for k in FILES]
    doc = list(map(verified,files))
    audit(doc)
    info = provenance((*CODE,"excess_lower","excess_join"),[*family.files,*files])
    rows = [refine(family,w) for w in doc[2]["rows"]]
    demand(info==provenance((*CODE,"excess_lower","excess_join"),[*family.files,*files]),
           "input drift")
    return dict(**info,passed=True,delta=["0.395","0.398"],T_P_below=LIGHT.pair()[0],
                T_Q_above=HEAT.pair()[1],minimum_separation=fmt(HEAT.hi-LIGHT.lo),
                rows=rows,scope="Global maxima of P and signed Q. Uniqueness of maximal "
                "temperatures not required below .3975.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
