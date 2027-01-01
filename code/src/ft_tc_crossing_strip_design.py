"""Invert certified peak retention and both previously declared absolute cuts."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_jacobian import MODULES, hull
from ft_tc_crossing_strip_joint import (Family, LOW, point, box, I, pair, intersect,
    verified, provenance, demand, write, surface, point_values, at_joint)
from ft_tc_strong_trade import ABS, REL

SOURCES = (*MODULES,"crossing_strip_design","strong_trade")
# Candidate brackets only. Both signs and the peak positions are checked at run time.
ABS_BRACKETS = {
    "0.3985":(1,(".137",".139"),{
        "P":(".398587447",".398587453"),"Q":(".398602716",".398602727"),
        "both":(".39859464",".398594645")}),
    "0.3995":(2,(".133",".136"),{
        "P":(".39954747185",".39954747192"),"Q":(".39952634507",".39952634515"),
        "both":(".39953682129",".39953682131")})}

REL_BRACKETS = {
    ".89":(0,(".39808",".39810")), ".90":(1,(".39875465",".39875499")),
    ".925":(2,(".399614460",".399614464")),
    ".95":(2,(".3999860063",".3999860072")),
    ".975":(4,(".4001661345",".400166136")),
    ".99":(4,(".400228607",".400228611")),
    ".993":(4,(".400238416",".400238421"))}
KEYS = ("T_joint","g_joint","P_joint","Q_joint","relative")


def joint_root(family,i,bracket,key,target):
    vals = [point_values(family,point(d),i) for d in bracket]
    sign = 1 if key=="relative" else -1
    y = [(z[key]-target)*sign for z in vals]
    demand(y[0].hi<0<y[1].lo,"joint bracket "+key+str(bracket))
    h = {k:hull([z[k] for z in vals]) for k in KEYS}
    h[key] = intersect(h[key],target)
    return dict(delta=box(bracket).pair(),oriented=[q.pair() for q in y],values=pair(h))


def absolute_root(family,i,bracket,t,p,q):
    s = q/p
    def crossing(d):
        c,w = surface(family,d,i)
        y = at_joint(c,w,t,s)
        return {k:y[k] for k in ("T","g","P","Q")}
    v = [crossing(point(b)) for b in bracket]
    demand(v[0]["P"].lo>p.hi and v[1]["P"].hi<p.lo,"absolute bracket")
    d = box(bracket)
    y = crossing(d)
    values = point_values(family,d,i)
    demand(values["T_P"].hi<t.lo<t.hi<values["T_Q"].lo,"absolute inside arc")
    intersect(y["P"],p)
    intersect(y["Q"],q)
    return dict(delta=d.pair(),ratio=s.pair(),left=pair(v[0]),right=pair(v[1]),
                values=pair(y),relative=pair(dict(P=p/values["P_max"],Q=q/values["Q_max"])))


def run(folder):
    family = Family(folder)
    files = [folder/(name+".json") for name in ("joint","front","jacobian")]+family.files
    src = provenance(SOURCES,files)
    j,f,z = map(verified,files[:3])
    demand(j["passed"] and f["passed"] and z["passed"] and
           j["delta"]==f["delta"]==z["delta"] and j["tip"]==f["tip"]==z["tip"],"priors")
    base = point_values(family,I(LOW.lo),0)
    demand(point(REL[0]).hi<base["relative"].lo<base["relative"].hi<point(REL[1]).lo
           and all(k in REL_BRACKETS for k in REL[1:]),"baseline")
    absolute = {}
    for label,(i,t,cuts) in ABS_BRACKETS.items():
        p,q = map(point,ABS[label])
        k = absolute_root(family,i,cuts["both"],box(t),p,q)
        x = joint_root(family,i,cuts["P"],"P_joint",p)
        y = joint_root(family,i,cuts["Q"],"Q_joint",q)
        lo,hi,name = (x,y,"P") if box(x["delta"]).hi<box(y["delta"]).lo else (y,x,"Q")
        demand((box(lo["delta"]).hi<box(k["delta"]).lo and
               box(k["delta"]).hi<box(hi["delta"]).lo and
               box(lo["values"]["relative"]).hi<box(hi["values"]["relative"]).lo and
               (box(x["values"]["Q_joint"])-q).sign()==(p-box(y["values"]["P_joint"])).sign()
                == (1 if name=="P" else -1)),"active threshold")
        absolute[label] = dict(target=pair(dict(P=p,Q=q)),joint_P=x,joint_Q=y,
            last=k,limiting=name,best=lo["values"]["relative"])
        print(label,name,flush=True)
    relative = {}
    end = LOW.lo
    for key,(i,bracket) in REL_BRACKETS.items():
        row = joint_root(family,i,bracket,"relative",point(key))
        d = box(row["delta"])
        demand(d.lo>end,"strictly ordered crossings")
        end = d.hi
        quot = {}
        for label,old in absolute.items():
            p,q = [box(row["values"][k+"_joint"])/box(old["target"][k]) for k in ("P","Q")]
            # All absolute signals are maximized simultaneously at this d.
            quot[label] = pair(dict(P=p,Q=q,common=I(min(p.lo,q.lo),min(p.hi,q.hi))))
        relative[key] = dict(**row,ratios=quot)
        print(key,flush=True)
    demand(box(relative[".90"]["ratios"]["0.3985"]["common"]).hi<point(".89").lo and
           box(relative[".925"]["ratios"]["0.3995"]["common"]).hi<point(".90").lo,
           "absolute penalties")
    demand(src["hashes"]==provenance(SOURCES,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=j["delta"],tip=j["tip"],at_low=pair(base),
        absolute=absolute,relative=relative,
        scope="Thermodynamic coexistence, d >= .398 until the fold. Numerical cuts "
        "express design choices and carry no experimental calibration.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
