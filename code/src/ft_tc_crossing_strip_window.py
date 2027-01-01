"""Simultaneous absolute and 85%/95% relative cuts, including parameter tolerances."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_trade import MODULES, ABS, I, S, point, box, pair, provenance, demand
from ft_tc_crossing_strip_joint import (Family, STAGES, station, surface, write, intersect,
    verified, motion, partials, mid, ZERO)
from ft_tc_strong_trade import solve
from ft_tc_crossing_strip_joint_tip import hull

CODE = (*MODULES,"crossing_strip_window")
P0,Q0 = map(point,ABS["0.3985"])
RP,RQ = point(".85"),point(".95")
T = box([".140868",".140874"])
BAND = box([".39849395",".39849405"])


def peaks(family,d,i):
    c,w = surface(family,d,i)
    a,b = [station(c,w,k,STAGES[i][3](d,k)) for k in ("P","Q")]
    return c,w,a,b


def thresholds(family,d,i):
    c,w,p,q = peaks(family,d,i)
    t = (I(p["T"].hi),I(q["T"].lo))
    out = {}
    for tag,k,target in (("P0","P",P0),("Q0","Q",Q0),
                         ("A","P",p["P"]*RP),("B","Q",q["Q"]*RQ)):
        z = solve(c,t,k,target)
        out[tag] = pair(z)
    return out


def margins(c,w,p,q,t):
    y = partials(c,w,t)
    values = dict(g=y["g"],P=y["P"],Q=y["Q"],A=y["P"]-RP*p["P"],B=y["Q"]-RQ*q["Q"])
    slopes = dict(g=motion(y,ZERO),P=y["P_d"],Q=y["Q_d"],
                  A=y["P_d"]-RP*p["P_d"],B=y["Q_d"]-RQ*q["Q_d"])
    demand(y["Pt"].hi<0<y["Qt"].lo and y["Mt"].lo>0,"Pareto orientation")
    return values,slopes


def run(folder):
    family = Family(folder)
    files = [folder/"trade.json",folder/"summary.json"]+family.files
    source = provenance(CODE,files)
    checks = list(map(verified,files[:2]))
    demand(all(y["passed"] for y in checks),"prior")
    old = thresholds(family,point(".3985"),1)
    new = thresholds(family,mid(BAND),0)
    temp = lambda x,k:box(x[k]["T"])
    demand(temp(old,"P0").hi<temp(old,"B").lo and temp(old,"B").hi<temp(old,"A").lo,
           "conflict at .3985")
    demand(all(temp(new,k).hi<T.lo for k in ("Q0","B")) and
           all(temp(new,k).lo>T.hi for k in ("P0","A")),"center thresholds")
    a = peaks(family,BAND,0)
    b = peaks(family,mid(BAND),0)
    demand(a[2]["T"].hi<T.lo<T.hi<a[3]["T"].lo,"inside arc")
    ends=[]
    for t in (I(T.lo),I(T.hi)):
        broad,slope = margins(*a,t)
        narrow,_ = margins(*b,t)
        v = {k:intersect(y,narrow[k]+(BAND-mid(BAND))*slope[k]) for k,y in broad.items()}
        demand(v["P"].lo>P0.hi and v["Q"].lo>Q0.hi and min(v[k].lo for k in ("A","B"))>0,
               "threshold margins")
        ends.append(dict(T=t.pair(),slopes=pair(slope),values=pair(v)))
    left,right = [box(y["values"]["g"]) for y in ends]
    inner = I(right.hi,left.lo)
    demand(inner.lo<inner.hi,"common g interval")
    demand(source["hashes"]==provenance(CODE,files)["hashes"],"source drift")
    return dict(**source,passed=True,old=old,center=new,delta=BAND.pair(),T=T.pair(),ends=ends,
                g_common=inner.pair(),g_cover=hull([left,right]).pair(),
                scope="For any d in delta and any T in T use g=g_c(T,d). Alternatively "
                "at that d choose any coupling in g_common and tune T to the unique "
                "coexistence point within T. Not a box of independent T and g.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
