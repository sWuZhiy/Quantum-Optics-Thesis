"""Join the first strip to d=.4. An isolated T=0 endpoint is treated separately."""
import argparse
import json
from pathlib import Path

from ft_tc_crossing_strip_edge_local import EDGE
from ft_tc_crossing_strip_edge_peaks import TURN, WINDOWS, audit
from ft_tc_crossing_strip_edge_quartic import band
from ft_tc_crossing_strip_join import (DOMAIN, BASE, BRIDGE, CODE, START, FINISH, MAX_X,
                                       I, S, fmt, scaled, box, contiguous, verified,
                                       provenance, demand, write, envelope, extrema,
                                       check_bridge)
from ft_tc_low_peaks import pair

SOURCES = (*CODE,"crossing_strip_edge_local","crossing_strip_edge_peaks",
           "crossing_strip_edge_join","crossing_strip_edge_quartic","low_peaks")
WHOLE = I(DOMAIN.lo,EDGE.hi)


def check_order(rows,left,right):
    contiguous(rows,"delta",EDGE.lo,EDGE.hi)
    slopes = envelope(rows)
    width = I(EDGE.hi-EDGE.lo)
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


def merge(a,b):
    out = {}
    for k,v in a.items():
        p,q = box(v),box(b[k])
        demand(not (p-q).sign(),"longitudinal link "+k)
        out[k] = I(min(p.lo,q.lo),max(p.hi,q.hi)).pair()
    return out


def run(folder):
    inputs = [folder/("edge-"+name+".json") for name in ("cold","peaks","far","hot","shift")]
    others = [folder/"join.json",folder/"audit.json",BASE/"peaks9.json"]
    files = [*inputs,*others,BRIDGE]
    src = provenance(SOURCES,files)
    old,summary,anchors = map(verified,others)
    demand(old["passed"] and summary["passed"] and old["delta"]==DOMAIN.pair() and
           DOMAIN.hi==EDGE.lo and anchors["cases"][-1]["delta"]==fmt(EDGE.lo),"old strip")
    data = list(map(verified,inputs))
    demand(all(r["passed"] and r["delta"]==EDGE.pair() for r in data),"edge domains")
    cold,arc,far,hot,shift = data
    demand(box(cold["T"]).pair()==I(0,START.hi).pair() and
           box(arc["T"]).pair()==I(START.lo,FINISH.hi).pair() and
           box(far["T"]).lo<=START.lo<FINISH.hi<=box(far["T"]).hi and
           scaled(arc["upper_x"])==scaled(far["x_min"])==MAX_X.lo and
           hot["beta"]==["0","16/3"],"domain joints")
    bridge = check_bridge()
    demand(scaled(json.loads(BRIDGE.read_bytes())["model"]["bounds"][-1])>=EDGE.hi,"bridge edge")
    contiguous(cold["cells"],"delta",EDGE.lo,EDGE.hi)
    margins = {k:fmt(min(scaled(v["margins"][k]) for v in cold["cells"])) for k in ("M","P","Q")}
    demand(min(map(scaled,margins.values()))>0 and cold["sextic"][0]==3 and
           cold["quartic"]==pair(band()),"cold extrema and zero-T onset")
    cells = [{k:box(v) for k,v in r.items()} for r in arc["cells"]]
    local = audit(cells)
    demand(local["sectors"]==arc["sectors"] and local["lower"]==arc["lower"] and
           cells[-1]["F"].lo>0 and arc["T_star"]==TURN.pair(),"local extrema")
    left = extrema(anchors["cases"][-1])
    right = shift["anchor"]["values"]
    ranges,slopes,secants = check_order(shift["cells"],left,right)
    demand(slopes==shift["derivatives"],"slope records")
    for k,v in WINDOWS.items():
        t = box(ranges["T_"+k])
        demand(v.lo<t.lo<t.hi<v.hi,"temperature sanity")
    for k,j in (("dT","dT"),("dg","dg"),("contrast_P","relative_P"),
                ("contrast_Q","relative_Q")):
        demand(box(ranges[k]).lo>scaled(local["lower"][j]),"integral sanity")
    all_cold = pair(band(WHOLE))
    demand(src["hashes"]==provenance(SOURCES,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=WHOLE.pair(),T=["0","infinity"],x=["0","infinity"],
                bounds=merge(old["bounds"],ranges),d_dDelta=merge(old["d_dDelta"],slopes),
                cold=all_cold,edge=dict(bounds=ranges,delta=EDGE.pair(),T_star=TURN.pair(),
                derivatives=slopes,secants=secants,margins=margins,bridge=bridge),
                scope="Both peak temperatures are unique. Strict coexistence below T_star "
                      "except at Delta=.4, T=0 where the unique optimizing x is zero. "
                      "No uniqueness or latent-heat sign inferred in the interior of T<.06.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
