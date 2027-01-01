"""Check the fixed-coupling package, seams, topology and source dependencies.

This is a fast structural audit. Replay the generating scripts to recompute
individual interval signs from the integer traces.
"""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path

from ft_tc_crossing_roots import HERE,ENTRY,EXIT,HALFWIDTH,CENTRES
from ft_tc_crossing_roots_cold import HI,SMALL,B1,B2,SEAMS,TINY,params
from ft_tc_crossing_roots_fold import ALL_Z,FIELD,BETA
from ft_tc_crossing_roots_warm import CENTRAL,domains
from ft_tc_crossing_roots_continuous import T as CT, D as CD, X as CX
from ft_tc_scaleup_field_fold import pt,demand,provenance
from ft_tc_global_report import ROOT,sha,write
from ft_tc_enclosure import I,S,scaled,fmt
from ft_tc_upper_join import verified,box


def chain(items,a,b):
    demand(a<b and items and items[0].lo==a and items[-1].hi==b and
           all(y.lo<y.hi for y in items) and
           all(u.hi==v.lo for u,v in zip(items,items[1:])),"seam mismatch")


def tiles(rects,b,x):
    covered=0
    for i,(p,q) in enumerate(rects):
        demand(b.lo<=p.lo<p.hi<=b.hi and x.lo<=q.lo<q.hi<=x.hi,"tile domain")
        covered+=(p.hi-p.lo)*(q.hi-q.lo)
        for v,w in rects[:i]:
            demand(max(p.lo,v.lo)>=min(p.hi,v.hi) or max(q.lo,w.lo)>=min(q.hi,w.hi),
                   "tile overlap")
    demand(covered==(b.hi-b.lo)*(x.hi-x.lo),"incomplete tiling")


def raw_audit():
    files=sorted(p for p in HERE.rglob("*.gz") if p.relative_to(HERE).parts[0]!="detect")
    groups=Counter()
    checked=set()
    for path in files:
        doc=json.loads(gzip.decompress(path.read_bytes()))
        demand(doc["seed"] is None and doc["J"]=="-0.2" and doc["omega"]=="1","raw metadata")
        demand(doc["hashes"],"no dependencies")
        for name,v in doc["hashes"].items():
            if (name,v) not in checked:
                p=(ROOT/name).resolve()
                demand(p.is_relative_to(ROOT) and sha(p)==v,"raw source drift "+name)
                checked.add((name,v))
        groups[path.relative_to(HERE).parts[0]]+=1
    demand(groups=={"worker":24,"warm":16,"cold":2,"fold":76,"nodes.json.gz":1,"channel":5},
           "raw package")
    return files,dict(groups)


def cold(data):
    n=0
    for z,record in zip((4,5),data["rows"],strict=True):
        d,g,k=params(z)
        demand(record["delta"]==d.pair() and record["k"]==k.pair() and record["g_max"]==g.pair()
               and box(record["ultra"]["slack"]).lo>0,"cold constants")
        grid=[(pt(t1).inv(),pt(t0).inv(),pt(x),HI) for t0,t1,x in SEAMS]
        grid.extend([(pt(".14").inv(),B1,I(0),HI),(B1,B2,I(0),SMALL)])
        for slab,(a,b,x,y) in zip(record["slabs"],grid,strict=True):
            demand(slab["x"]==I(x.lo,y.hi).pair(),"cold x interval")
            chain([box(v["beta"]) for v in slab["slabs"]],a.lo,b.hi)
            demand(all(row["n"]>0 and scaled(row["margin"])>0 for row in slab["slabs"]),
                   "cold sign")
            n+=len(slab["slabs"])
        for row,(b,x,y) in zip(record["absolute"],((B1,SMALL,HI),(B2,TINY,SMALL)),strict=True):
            demand(row["beta"]==b.pair() and row["x"]==I(x.lo,y.hi).pair() and
                   row["n"]>0 and scaled(row["margin"])>0,"absolute pressure")
    return n


def check_cells(cells,a,b,x,y,ordered=False):
    chain([box(v["beta"]) for v in cells],a,b)
    for row in cells:
        f=box(row["x"])
        demand((0<f.lo<=f.hi<scaled(".02")) if ordered else (x==f.lo and y==f.hi),
               "thermal trial")
        demand(len(row["positive"])==(1 if ordered else 4) and
               all(scaled(v)>0 and n>0 for v,n in row["positive"]),"Schur sign")


def warm(data):
    n=0
    for z,mode in ((4,"normal"),(4,"ordered"),(5,"normal"),(5,"conditioned")):
        for key,a,b,x,y in domains(z,mode):
            cells=[c for item in data["rows"] if (item["z"],item["mode"])==(z,mode)
                   for slab in item["rows"] if slab["label"]==key for c in slab["cells"]]
            check_cells(cells,pt(b).inv().lo,pt(a).inv().hi,scaled(x),scaled(y),mode=="ordered")
            n+=len(cells)
    return n


def roots(data):
    widths=[]
    for z,record in zip((4,5),data["bands"],strict=True):
        for i,row in enumerate(record["sections"]):
            demand(row["g"]==(CENTRES[z]+HALFWIDTH*(i-1)).pair(),"section")
            a,b=box(row["entry"]["T"]),box(row["exit"]["T"])
            demand((b-a).lo>0 and row["width"]==(b-a).pair(),"temperature width")
            for key,direction in (("entry",1),("exit",-1)):
                rec=row[key]
                if z==4:
                    demand(box(rec["Q"]).sign()==direction and box(rec["P"]).lo>0 and
                           box(rec["H"]).hi<0,"first-order root")
                    demand([box(v).sign() for v in rec["wider_test"]]==[direction,-direction],
                           "guard signs")
                else:
                    demand(rec["P"]==rec["Q"]==I(0).pair() and
                           box(rec["alpha_T"]).sign()==direction,"continuous roots")
        if z==4:
            for rec,region,s in zip(record["checks"],(ENTRY,EXIT),(1,-1),strict=True):
                chain([box(v["T"]) for v in rec],region[0].lo,region[0].hi)
                demand(all(box(v["Fbeta"]).sign()==s and box(v["Fxx"]).lo>0
                           for v in rec),"first-order uniqueness")
        else:
            chain([box(v["T"]) for v in record["checks"]],*map(scaled,CENTRAL[z]))
        widths.append(record["sections"][1]["width"])
    return widths


def fold(data):
    check_cells(data["outer"][0],BETA.lo,BETA.hi,0,FIELD.lo)
    check_cells(data["outer"][1],BETA.lo,BETA.hi,FIELD.hi,HI.hi)
    proof=data["convexity"]
    tiles([(box(v["beta"]),box(v["x"])) for v in proof["Hessian"]],BETA,FIELD)
    demand(all(box(v["det_shifted"]).lo>0 and box(v["Fxx"]).lo>scaled(".003")
               for v in proof["Hessian"]),"Schur curvature")
    demand(box(proof["dz"]).lo>0 and box(proof["trace"]).lo>0,"fold orientation")
    for row in data["folds"]:
        u,v=row["guards"]
        demand(box(u["minimum"]).hi<0<box(v["minimum"]).lo and
               ALL_Z.lo<box(row["z"]).lo<box(row["z"]).hi<ALL_Z.hi,"fold signs")
    return len(proof["Hessian"])


def continuous(data):
    a,b=map(scaled,CENTRAL[5])
    for slab,(t,x) in zip(data["outer"],((I(a,CT.lo),0),(I(CT.hi,b),0),(CT,CX.hi)),
                           strict=True):
        r=t.inv()
        check_cells(slab,r.lo,r.hi,x,HI.hi)
    chain([box(v["T"]) for v in data["small"]],CT.lo,CT.hi)
    demand(all(min(map(scaled,v["lower"]))>0 for v in data["small"]),"continuous field")
    demand(data["delta"]==CD.pair() and box(data["alpha_Delta"]).hi<0 and
           box(data["alpha_TT"]).hi<0 and box(data["heights"][0]).lo>0 and
           box(data["heights"][1]).hi<0,"continuous orientation")
    return len(data["small"])


def branch(amplitude,interior):
    demand(scaled(amplitude["first"]["margin"])>0,"ordered branch convexity")
    chain([box(v["T"]) for v in amplitude["second"]["cells"]],CT.lo,CT.hi)
    demand(all(box(v["slope"]).lo>0 and box(v["Dxx0"]).lo>0
               for v in amplitude["second"]["cells"]),"ordered branch uniqueness")
    cells=interior["cells"]
    tiles([(box(v["beta"]),box(v["x"])) for v in cells],BETA,FIELD)
    demand(all(min(map(scaled,v["lower"]))>0 for v in cells),"interior sign")
    e,s=interior["centres"]
    demand(box(e["T"]).hi<box(s["T"]).lo,"thermal centres")
    return dict(Counter(v["case"] for v in cells))


def channel(data):
    x=box(data["field"])
    b=CT.inv()
    check_cells(data["outer"],b.lo,b.hi,x.hi,HI.hi)
    chain([box(v["beta"]) for v in data["cells"]],b.lo,b.hi)
    demand(all(min(box(row[k]).lo for k in ("wx","wxx","curvature","peak"))>0 and
               box(row["wxb"]).hi<0 for row in data["cells"]),"continuous interior")
    for key,row in zip(("d","energy","entropy"),data["centres"],strict=True):
        demand(row["key"]==key and [box(u[key]).sign() for u in row["guards"]]==[1,-1],
               "thermal centres")
    a,b,c=[box(v["T"]) for v in data["centres"]]
    demand(a.hi<b.lo and b.hi<c.lo,"thermal order")
    return len(data["outer"])


def run():
    names=("cold","warm","roots","fold","continuous","amplitude","interior","laws","channel")
    docs={k:verified(HERE/(k+".json")) for k in names}
    demand(all(row["passed"] for row in docs.values()),"run failed")
    files,groups=raw_audit()
    files.extend([HERE/(k+".json") for k in names])
    code=("crossing_roots_audit","crossing_roots","crossing_roots_fold",
          "crossing_roots_continuous","crossing_roots_cold","crossing_roots_warm",
          "upper_join","enclosure","global_report","scale_field")
    return dict(**provenance(code,files),passed=True,groups=groups,
                low=cold(docs["cold"]),warm=warm(docs["warm"]),widths=roots(docs["roots"]),
                Hessian=fold(docs["fold"]),small=continuous(docs["continuous"]),
                channel=channel(docs["channel"]),branch=branch(docs["amplitude"],docs["interior"]),
                scope="Dependency, sign and coverage checks only. Recompute interval "
                      "values by replaying each generator.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path)
    args=cli.parse_args()
    obj=run()
    if args.output:
        demand(not args.output.exists(),"output exists")
        write(args.output,obj)
    print({k:obj[k] for k in ("passed","groups","low","warm","Hessian","small","branch")})
