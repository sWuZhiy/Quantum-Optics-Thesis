"""All-temperature seam checks with explicit re-evaluation of the signed heat."""
import argparse
from fractions import Fraction as F
from pathlib import Path
from ft_tc_return_field import Family, Section, TEMP, evaluate, BASE, G, pt, I, box, fmt, scaled
from ft_tc_return_witness import NAMES, FILES, demand, provenance, write, contiguous, verified
from ft_tc_return_cover import LEFT, RIGHT

LOCAL = [BASE/s for s in ("hot/hot.json","field/witness.json","field/cover.json",
                            "field/response.json","field/ramp.json")]
CODE = (*NAMES,"return_cover","return_join")


def anchors(data):
    cold,zero,ring,bridge,heat,hot,witness,cover,response,ramp = data
    demand(all(d["passed"] for d in data),"inputs")
    for v in (cold,ring,hot,witness,cover,response):
        demand(v["delta"]==G.pair(),"field range")
    for v in (cold,hot,witness,cover,response):
        contiguous(v["rows"],"delta",G.lo,G.hi)
    demand(cold["T"]==["0",fmt(TEMP.lo)] and cover["T"]==TEMP.pair() and
           hot["T"]==[fmt(TEMP.hi),"0.1875"] and response["T"]==I(LEFT,RIGHT).pair(),
           "temperature endpoints")
    demand(list(map(F,ring["T"]))==[F(".06"),F(1,6)] and
           list(map(F,bridge["T"]))==[F(1,6),F(3,16)] and
           list(map(F,heat["beta"]))==[0,F(16,3)] and
           heat["delta"]==["0.39","0.398"],"temperature seam")
    band = next(x for x in bridge["parts"] if x["delta"]==G.pair())
    demand(F(ring["x_min"])==F(band["x_min"])==F(hot["x_max"])==F(".06"),"x seam")
    out = []
    for v,c,h in zip(witness["rows"],cold["rows"],hot["rows"],strict=True):
        demand(v["delta"]==c["delta"]==h["delta"],"shared witnesses")
        p,q = box(v["P_boundary"]),box(v["Q_boundary"])
        a = [p.lo-scaled(c["P_max"]),q.lo-scaled(c["abs_Q_max"]),
             box(v["P0"]).lo-scaled(h["P_max"]),q.lo-scaled(h["abs_Q_max"])]
        demand(min(a)>0 and min(map(scaled,v["margins"]))>0,"peak comparison")
        contiguous(h["cells"],"T",TEMP.hi,scaled(".1875"))
        out.append(a)
    for d in response["rows"]:
        contiguous(d["rows"],"T",LEFT,RIGHT)
        for r in d["rows"]:
            demand(box(r["fixed"]).lo>0>box(r["along"]).hi,"opposite response")
    demand(box(ramp["markers"][0]["eta"]).hi<scaled(".99")<
           box(ramp["markers"][-1]["eta"]).lo,"tracking speeds")
    return [fmt(min(a)) for a in zip(*out)]


def run():
    f = Family()
    files = [*f.files,*FILES,*LOCAL]
    info = provenance(CODE,files)
    data = list(map(verified,FILES+LOCAL))
    a = anchors(data)
    rows = []
    for r in data[7]["rows"]:
        c = Section(f,box(r["delta"]))
        contiguous(r["cells"],"T",TEMP.lo,TEMP.hi)
        cluster = [v for v in data[6]["rows"] if c.d.lo<=box(v["delta"]).lo<c.d.hi]
        contiguous(cluster,"delta",c.d.lo,c.d.hi)
        q = scaled(r["Q_lower"])
        p = scaled(r["P0_lower"])
        demand(q==min(box(v["Q_boundary"]).lo for v in cluster) and
               p==min(box(v["P0"]).lo for v in cluster),"reference value")
        checks = []
        for v in r["cells"]:
            demand(min(scaled(v[k]) for k in ("gv","curvature","top","outside"))>0,"geometry")
            t = box(v["T"])
            demand(not any(t.lo<j<t.hi for j in (LEFT,RIGHT)),"tile split")
            if t.hi<=RIGHT:
                u = evaluate(c.on(t))["Q"]
                demand(fmt(u.hi)==v["Q_upper"] and u.mag()<q,"unsigned heat")
                checks.append([t.pair(),u.pair(),fmt(q-u.mag())])
            if t.lo>=LEFT:
                if "P_upper" in v:
                    demand(t.lo>=RIGHT and scaled(v["P_upper"])<p,"late gain")
                else:
                    demand(scaled(v["Pt"])<0,"monotone")
        rows.append(dict(delta=c.d.pair(),checks=checks))
        print(r["delta"],flush=True)
    demand(info==provenance(CODE,files),"provenance")
    return dict(**info,passed=True,delta=G.pair(),margins=a,rows=rows,
                scope="Any maximum of P, Q or |Q|. Comparison only, no peak count.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
