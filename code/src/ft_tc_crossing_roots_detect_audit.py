"""Check registered dependencies, parameter tables and optional exact replays.

Run from the repository root with --replay to recompute the math certificates
in memory. The PNG is verified by recorded SHA-256, not used as numeric input.
"""
import argparse
from importlib import import_module
import json
from ft_tc_crossing_roots_detect_static import (
    OUT,verified,box,scaled,D,G,S,I,demand,power,pt)
from ft_tc_global_report import sha

JOBS=("one","count","reverse","refine","joint","cubic","concentration","fourier","mixture","band")
ALPHA=scaled(".05")
TPS=[".2067",".2074",".2085",".2097"]


def span(rows,n,m):
    demand(rows and rows[0]["first"]==n and rows[-1]["last"]==m,"range endpoints")
    demand(all(q["first"]<=q["last"] for q in rows) and
           all(a["last"]+1==b["first"] for a,b in zip(rows,rows[1:])),"range tiling")


def check_optical(one,count,reverse,refine):
    demand(all(p["T"]==TPS for p in (one,count,refine)) and
           reverse["T"]==TPS[:2],"preparations")
    demand(one["nsmall"]==95 and box(one["jeffreys"]).hi<5*S,"small rings")
    a=one["necessary"]
    b=refine["necessary"]
    span(a,96,38000000)
    span(b,38000001,38750000)
    for w in [*(pt(q["loss"]) for q in a),*(box(q["loss"]) for q in b)]:
        demand(w.lo>0 and w.hi<=4*S and power(1-w/4,4).hi<S-ALPHA,"overlap")
    r=refine["sufficient"]
    demand(r["n"]==44600000 and r["cuts"]==[".082",".113"] and
           sum(box(y).hi for y in r["risks"])<ALPHA,"decoder")
    span(reverse["inversion"],2000000,4000000)
    span(reverse["recovery"],9000000,19999999)
    demand(min(scaled(x) for z in reverse["inversion"]+reverse["recovery"]
               for x in z["gaps"])>0,"inversion")
    y=reverse["permanent"]
    demand(y["n"]==20000000 and box(y["B"]).lo>box(y["A"]).hi and
           2*box(y["margin"]).hi<box(y["cut"]).lo,"restoration")
    demand(all(scaled(x["failure"])<ALPHA for x in count["rows"])
           and all(box(x["failure"]).hi<ALPHA for x in refine["repeated"])
           and all(box(x["risk"]).hi<ALPHA for x in refine["ranked"])
           and box(refine["order"]["risk"]).hi<ALPHA,"sampling")
    return {"decoder":[b[-1]["last"]+1,r["n"]],"contrasts":len(reverse["samples"])}


def check_thermal(joint,cubic,concentration,fourier,mix):
    for data,key in ((joint,"failure"),(cubic,"risk")):
        demand(all(box(r[key]).hi<ALPHA for r in data["joint"]),"unimproved thermal risk")
        demand([r["edge"] for r in data["sides"]]==["entry","exit"],"edge order")
    for s in cubic["sides"]:
        z=s["mean"]
        for a in ("heat_ratio","photon_ratio"):
            q=box(z[a])
            demand(scaled(".95")<q.lo<=q.hi<scaled("1.05"),"joint means")
    rows=concentration["range"]
    low=19000000000
    span(rows,low,865000000000)
    for r in rows:
        span(r["spans"],r["first"],r["last"])
        demand(all(box(v["failure"]).lo>ALPHA for v in r["spans"]),"projection lower bound")
    a=fourier["necessary"]
    demand(a["first"]==low and low<=a["exchange"]==cubic["sides"][1]["necessary"]["lower_total"]
           and a["last"]==mix["necessary"]["first"] and
           a["last"]+1==a["n_minimum"] and box(a["bounds"]["success"]).hi<S-ALPHA,
           "Fourier lower bound")
    demand(sum(r["checked"] for r in fourier["blocks"])==4096 and
           all(box(r["risk"]).hi<ALPHA for r in fourier["sufficient"]),"Fourier sampling")
    demand(box(mix["necessary"]["success"]).hi<S-ALPHA and
           box(mix["sufficient"]["total"]).hi<ALPHA and
           mix["necessary"]["last"]+1==mix["n_minimum"]==5480000000001 and
           mix["sufficient"]["n"]==6400000000000,"one independent pair")
    return {"path_blocks":4096,"paired":[mix["n_minimum"],mix["sufficient"]["n"]]}


def check_band(row):
    demand(row["T"]==TPS and row["gates"]==[[700,1340],[1170,None]]
           and box(row["step"]).lo==scaled(".0001"),"apertures")
    count=0
    for mode,err,minimum in (("clean",0,1000000),("noisy",20,2000000)):
        regime=row[mode]
        table=regime["table"]
        demand(regime["error"]==err and table[0]["first"]==minimum,"noise condition")
        first=minimum
        for j,item in enumerate(table):
            demand(item["first"]==first and box(item["failure"]).hi<ALPHA,"sampling risk")
            for s in item["segments"]:
                demand(s["first"]==first<s["last"],"size cover")
                first=s["last"]
                count+=1
            aim=list(map(scaled,item["terms"]))
            def check(q):
                a,b,c,d,e,f=map(box,q)
                demand(max(a.hi,d.hi)<=aim[0]<aim[1]<=min(b.lo,c.lo)
                       and e.hi<=aim[2]<aim[3]<=f.lo,"window probability")
            for part in table[j:]:
                for seg in part["segments"]:
                    check(seg["prob"])
            check(regime["forever"])
        demand(first==row["tail_start"],"infinite tail")
    return {"size_intervals":count}


def clean(row):
    return {k:v for k,v in row.items() if k not in ("python","base")}


def run(names=()):
    docs=[]
    for name in JOBS:
        row=verified(OUT/(name+".json"))
        demand(row["passed"] and row["g"]==G.pair() and row["delta"]==D.pair(),"configuration")
        docs.append(row)
    for stem in ("thresholds","resources"):
        figure=verified(OUT/(stem+".json"))
        demand(figure["figure"]==stem+".png" and
               sha(OUT/figure["figure"])==figure["sha256"],"plot checksum")
    result={**check_optical(*docs[:4]),**check_thermal(*docs[4:9]),**check_band(docs[9]),"records":len(docs)}
    print(result,flush=True)
    for name in names:
        suffix="" if name=="one" else "_"+name
        engine=import_module("ft_tc_crossing_roots_detect"+suffix)
        obj=engine.run()
        fresh=json.loads(json.dumps(obj))
        demand(clean(docs[JOBS.index(name)])==clean(fresh),"replay "+name)
        print("matched",name,flush=True)
    return result


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    flags=cli.add_mutually_exclusive_group()
    flags.add_argument("--replay",action="store_true")
    flags.add_argument("--only",nargs="+",choices=JOBS)
    args=cli.parse_args()
    run(JOBS if args.replay else args.only or ())
