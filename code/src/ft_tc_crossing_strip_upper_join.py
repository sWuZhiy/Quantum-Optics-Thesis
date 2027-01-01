"""Peak ordering on .4<=d<=.4001. No assumption of a single branch in the cold region."""
import argparse
import json
from pathlib import Path

from ft_tc_crossing_strip_upper_local import UpperStrip, UpperSlope, UPPER
from ft_tc_crossing_strip_upper_peaks import TURN, WINDOWS, audit
from ft_tc_crossing_strip_upper_shift import section, CODE
from ft_tc_crossing_strip_edge_join import merge, WHOLE, BRIDGE, check_bridge, contiguous
from ft_tc_crossing_strip_order import (SOURCES, BASE, Family, I, S, ZERO, power, scaled, fmt,
                                        box, demand, provenance, pair, write, verified, root,
                                        bending, extrema, distances, tighten, slopes, envelope)

MODULES = tuple(dict.fromkeys((*CODE,*SOURCES,"crossing_strip_upper_join")))
LOW = BASE.parent/"2027-01-01-ft-tc-lower"/"peaks.json"
DEEP = BASE.parent/"2027-01-01-ft-tc-deep"/"peaks.json"
FULL = I(WHOLE.lo,UPPER.hi)


def crossing(family,d):
    c = UpperStrip(family,d)
    w = UpperSlope(family,d)
    span = TURN
    f = lambda t:c.at(t).a[1][0]
    ft = lambda t:c.at(t).a[1][1]
    demand(f(I(span.lo)).hi<0<f(I(span.hi)).lo,"root bracket")
    t = root(span,f,ft)
    a = c.at(t)
    b = w.at(t)
    df = b.a[1][0]
    demand(df.lo>0 and ft(t).lo>0,"temperature gradients")
    dt = -df/ft(t)
    g = 1/(4*a.val(ZERO).sqrt())
    dg = -8*power(g,3)*(b.val(ZERO)+dt*a.val(ZERO,0,1))
    return dict(T=t,g=g,F_d=df,F_T=ft(t),T_star=dt,g_star=dg)


def implied(family,row):
    c = crossing(family,box(row["delta"]))
    k = lambda name:box(row["derivatives"][name])
    def gap(i):
        a,b = box(row["P"][i]),box(row["Q"][i])
        z = c[i]
        o = 1 if i=="T" else -1
        u,v = o*(b-a),o*(z-b)
        x,y = k("d"+i),o*(c[i+"_star"]-k(i+"_Q"))
        demand(min(u.lo,v.lo)>0 and max(x.hi,y.hi)<0,"ordering")
        return u,v,x,y
    return c,{i:gap(i) for i in ("T","g")}



def check_order(rows,left,right):
    contiguous(rows,"delta",UPPER.lo,UPPER.hi)
    slopes = envelope(rows)
    width = I(UPPER.hi-UPPER.lo)
    ranges = {}
    secants = {}
    for k,bounds in slopes.items():
        d = box(bounds)
        direction = 1 if k in ("T_P","g_P","g_Q") else -1
        demand(d.sign()==direction,"motion "+k)
        a,b = box(left[k]),box(right[k])
        rate = (b-a)/width
        demand(d.lo<=rate.lo<=rate.hi<=d.hi,"secant "+k)
        secants[k] = rate.pair()
        if direction<0:
            a,b = b,a
        demand(0<a.lo<=a.hi<b.lo<=b.hi,"endpoint "+k)
        ranges[k] = I(a.lo,b.hi).pair()
    return ranges,slopes,secants



def compare(family,record):
    a = I(scaled(record["delta"]))
    expected = extrema(dict(stations=record,metrics=record["metrics"]))
    t = section(family,a)
    p,q = [{k:box(v) for k,v in t[key].items()} for key in ("P","Q")]
    actual = dict(T_P=p["T"],T_Q=q["T"],g_P=p["g"],g_Q=q["g"],
                  peak_P=p["P"],peak_Q=q["Q"],dg=p["g"]-q["g"],dT=q["T"]-p["T"],
                  contrast_P=1-q["P"]/p["P"],contrast_Q=1-p["Q"]/q["Q"])
    demand(all(not (box(expected[k])-v).sign() for k,v in actual.items()),"legacy replay")
    return dict(delta=record["delta"],reference=expected,current=pair(actual))


def extend(family,order,left,right,shift):
    begin = distances(crossing(family,I(UPPER.lo)),{k:box(v) for k,v in left.items()})
    tip = crossing(family,I(UPPER.hi))
    end = distances(tip,{k:box(v) for k,v in right.items()})
    pieces = [(box(r["delta"]),*implied(family,r)) for r in shift["cells"]]
    tighten(pieces,begin,end)
    terms = [slopes(p) for p in pieces]
    gradients = envelope(terms)
    limits = {}
    c = crossing(family,I(UPPER.lo))
    up = dict(**begin,T_star=c["T"],g_star=c["g"])
    down = dict(**end,T_star=tip["T"],g_star=tip["g"])
    for k,v in gradients.items():
        a,b = up[k],down[k]
        secant = (b-a)/I(UPPER.hi-UPPER.lo)
        demand(box(v).lo<=secant.lo<=secant.hi<=box(v).hi,"secant "+k)
        if k!="g_star":
            a,b = b,a
        demand(0<a.lo<=a.hi<b.lo<=b.hi,"end order")
        limits[k] = I(a.lo,b.hi).pair()
    return dict(cells=terms,derivatives=merge(order["derivatives"],gradients),
                bounds=merge(order["bounds"],limits),last=pair(tip))


def run(folder):
    family = Family(folder)
    keys = ("upper-cold","upper-peaks","upper-bounds","upper-shift","edge-join","edge-shift","order")
    files = [*[folder/(k+".json") for k in keys],DEEP,LOW,BRIDGE,*family.files]
    src = provenance(MODULES,files)
    cold,arc,far,shift,old,stations,order,near,lower = map(verified,files[:9])
    demand(all(v["passed"] and v["delta"]==UPPER.pair() for v in (cold,arc,far,shift)),
           "new domain")
    demand(old["passed"] and old["delta"]==WHOLE.pair() and WHOLE.hi==UPPER.lo and
           stations["delta"][1]==fmt(UPPER.lo) and order["passed"],"old domain")
    demand(scaled(cold["T"][0])==0 and scaled(cold["T"][1])==scaled(arc["T"][0])
           and arc["T"]==[fmt(scaled(v)) for v in far["far_T"]] and
           arc["upper_x"]==far["x_min"] and far["hot_beta"]==["0","16/3"],"domain joints")
    bridge = check_bridge()
    demand(scaled(json.loads(BRIDGE.read_bytes())["model"]["bounds"][-1])>=UPPER.hi,
           "upper bridge")
    contiguous(cold["cells"],"delta",UPPER.lo,UPPER.hi)
    margins = {k:fmt(min(scaled(v["margins"][k]) for v in cold["cells"])) for k in ("M","P","Q")}
    demand(min(map(scaled,margins.values()))>0 and box(cold["S"]).lo>0,"cold signs")
    local = audit([{k:box(v) for k,v in r.items()} for r in arc["cells"]])
    demand(local["sectors"]==arc["sectors"] and local["lower"]==arc["lower"] and
           arc["T_star"]==TURN.pair(),"local extrema")
    left,right = stations["anchor"]["values"],shift["anchor"]["values"]
    ranges,drift,secants = check_order(shift["cells"],left,right)
    demand(drift==shift["derivatives"],"slope records")
    for k,v in WINDOWS.items():
        t = box(ranges["T_"+k])
        demand(v.lo<t.lo<t.hi<v.hi,"temperature sanity")
    data = extend(family,order,left,right,shift)
    comparisons = [compare(family,d["cases"][0]) for d in (near,lower)]
    demand(src["hashes"]==provenance(MODULES,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=FULL.pair(),T=["0","infinity"],x=["0","infinity"],
                bounds=merge(old["bounds"],ranges),d_dDelta=merge(old["d_dDelta"],drift),
                order=data,checks=comparisons,bridge=bridge,bending=bending(arc),
                new=dict(delta=UPPER.pair(),cold_margins=margins,secants=secants),
                scope="Positive signed and absolute heat maxima coincide. The cold upper "
                      "bounds suffice for both statements. Topology and entropy sign below "
                      ".06 are not assumed for d>.4.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
