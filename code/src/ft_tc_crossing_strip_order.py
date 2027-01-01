"""Locate the two peaks within the continuous onset-to-tricritical arc."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_edge_local import EdgeStrip, EdgeSlope, EDGE, DeltaSlope
from ft_tc_crossing_strip_edge_join import WHOLE
from ft_tc_crossing_strip_edge_peaks import TURN as UPPER, MODULES
from ft_tc_crossing_strip_edge_shift import section as section2
from ft_tc_crossing_strip_local import (Family, Strip, DOMAIN, point, box, I, S, ZERO, ONE,
                                        power, scaled, fmt, demand, BASE)
from ft_tc_crossing_strip_peaks import TURN
from ft_tc_crossing_strip_join import extrema
from ft_tc_crossing_strip_shift import section, envelope
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_rectangle import contiguous
from ft_tc_scale_field import provenance
from ft_tc_scale_series import intersect, root
from ft_tc_upper_join import verified

SOURCES = (*MODULES,"crossing_strip_peaks","crossing_strip_edge_shift",
           "crossing_strip_join","crossing_strip_order","crossing_strip_edge_join")


def crossing(family,d):
    left = d.hi<=DOMAIN.hi
    c = (Strip if left else EdgeStrip)(family,d)
    w = (DeltaSlope if left else EdgeSlope)(family,d)
    span = TURN if left else UPPER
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


def distances(c,v):
    result = {}
    for i in ("T","g"):
        o = 1 if i=="T" else -1
        a,b = v[i+"_P"],v[i+"_Q"]
        u,w = o*(b-a),o*(c[i]-b)
        result[i+"_PQ"] = u
        result[i+"_QS"] = w
        result["theta_"+i] = u/(u+w)
    return result


def tighten(pieces,begin,end):
    """Transport adjacent-peak differences from both endpoints to each common d."""
    for rev,boundary in [(False,begin),(True,end)]:
        cur = dict(boundary)
        for d,_,data in (reversed(pieces) if rev else pieces):
            delta = I(d.hi-d.lo)*(-1 if rev else 1)
            small = I(min(0,delta.lo),max(0,delta.hi))
            for i in ("T","g"):
                u,v,x,y = data[i]
                a,b = i+"_PQ",i+"_QS"
                u = intersect(u,cur[a]+x*small)
                v = intersect(v,cur[b]+y*small)
                cur[a] = intersect(u,cur[a]+x*delta)
                cur[b] = intersect(v,cur[b]+y*delta)
                data[i] = u,v,x,y

def slopes(piece):
    d,c,h = piece
    values = {}
    dr = dict(T_star=c["T_star"],g_star=c["g_star"])
    for key in ("T","g"):
        u,v,x,y = h[key]
        values[key+"_PQ"],values[key+"_QS"] = u,v
        values["theta_"+key] = u/(u+v)
        dr[key+"_PQ"],dr[key+"_QS"] = x,y
        dr["theta_"+key] = (x*v-y*u)/power(u+v,2)
    demand(all(v.sign()==(1 if k=='g_star' else -1) for k,v in dr.items()),'gap motion')
    return dict(delta=d.pair(),crossing=pair(c),bounds=pair(values),derivatives=pair(dr))


def point_data(family,data):
    d,v = data
    c = crossing(family,d)
    return distances(c,v),c


def inspect(family,data,left,right):
    pieces = [(box(r["delta"]),*implied(family,r)) for r in data["cells"]]
    tighten(pieces,left,right)
    return [slopes(p) for p in pieces]


def bending(doc):
    """For T from the photon peak to the upper crossing, -g'' is strictly positive."""
    rows = doc["cells"]
    lower = scaled(".1248")
    demand(scaled(doc["sectors"]["P"]["T"][0])>=lower,"photon lower bracket")
    cuts = []
    for row in rows:
        t = box(row["T"])
        if t.hi<=lower or box(row["F"]).lo>0:
            continue
        g,mt,st = map(lambda k:box(row[k]),("g","Mt","St"))
        z = 16*g*g*t*mt
        a = t*st-z-z*z/2
        demand(a.lo>0 and z.lo>0,"bending sign")
        cuts.append((a.lo,(g*a/(2*t*t)).lo))
    return dict(min_T=fmt(lower),count=len(cuts),sign_margin=fmt(min(a for a,b in cuts)),
                minus_g_TT=fmt(min(b for a,b in cuts)))


def halfway(family):
    span = box([".3997721526",".3997721533"])
    checks = []
    for side,sign in ((I(span.lo),1),(I(span.hi),-1)):
        row = section2(family,side)
        c,h = implied(family,row)
        u,v,x,y = h["T"]
        demand((u-v).sign()==sign,"halfway bracket")
        checks.append(dict(delta=fmt(side.lo),difference=(u-v).pair(),slope=(x-y).pair()))
    station = section2(family,span)
    c,h = implied(family,station)
    u,v,x,y = h["T"]
    demand((x-y).hi<0 and not (u-v).sign(),"halfway slope")
    i,j = h["g"][:2]
    return dict(delta=span.pair(),endpoints=checks,T_P=station["P"]["T"],T_Q=station["Q"]["T"],
                T_star=c["T"].pair(),g_P=station["P"]["g"],g_Q=station["Q"]["g"],
                g_star=c["g"].pair(),theta_g=(i/(i+j)).pair(),difference_d=(x-y).pair())


def run(folder):
    labels = ("edge-join","shift","edge-shift","peaks","edge-peaks")
    family = Family(folder)
    files = [*[folder/(label+".json") for label in labels],BASE/"peaks9.json",*family.files]
    src = provenance(SOURCES,files)
    join,old,new,p1,p2,anchors = map(verified,files[:6])
    demand(join["passed"] and join["delta"]==WHOLE.pair() and old["delta"]==DOMAIN.pair()
           and new["delta"]==EDGE.pair(),"domains")
    raw = [extrema(v) for v in anchors["cases"]]+[new["anchor"]["values"]]
    ends = []
    report = []
    for j,a in zip((DOMAIN.lo,DOMAIN.hi,EDGE.hi),raw,strict=True):
        p,c = point_data(family,(I(j),{k:box(v) for k,v in a.items()}))
        ends.append(p)
        report.append(dict(delta=fmt(j),distances=pair(p),crossing=pair(c)))
    rows = []
    for i,x in enumerate((old,new)):
        rows.extend(inspect(family,x,ends[i],ends[i+1]))
        print(len(rows),flush=True)
    contiguous(rows,"delta",WHOLE.lo,WHOLE.hi)
    slope = envelope(rows)
    ext = [{**e,"T_star":c["T"],"g_star":c["g"]} for e,c in
           [(ends[j],{k:box(v) for k,v in report[j]["crossing"].items()}) for j in (0,2)]]
    limits = {}
    for k,v in slope.items():
        a,b = ext[0][k],ext[1][k]
        secant = (b-a)/I(WHOLE.hi-WHOLE.lo)
        demand(box(v).lo<=secant.lo<=secant.hi<=box(v).hi,"secant "+k)
        if k!="g_star":
            a,b = b,a
        demand(0<a.lo<=a.hi<b.lo<=b.hi,"end order")
        limits[k] = I(a.lo,b.hi).pair()
    demand(2*box(limits["theta_g"]).hi<S,"coupling ratio")
    curvatures = [bending(d) for d in (p1,p2)]
    change = halfway(family)
    demand(src["hashes"]==provenance(SOURCES,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=WHOLE.pair(),anchors=report,bounds=limits,
                derivatives=slope,cells=rows,halfway=change,bending=curvatures,
                scope="Relative position of the latent-heat peak between the photon-density "
                      "peak and the upper thermal tricritical temperature. The temperature "
                      "midpoint is crossed once. The coupling midpoint is never crossed.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
