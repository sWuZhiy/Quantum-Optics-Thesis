"""Audit coverage, provenance and seams. Replay ft_tc_upper per panel for the bounds."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

from ft_tc_enclosure import I, S, scaled, fmt
from ft_tc_global_report import ROOT, OLD, sha, write
from ft_tc_open_trace import demand
from ft_tc_upper import ALL, axes, jobs, audit_partition, bounds_for, analytic, rescale, nodes


def box(pair):
    return I(*map(scaled,pair))


def verify_tiles(name,doc):
    limits = bounds_for(name)
    demand(doc["panel"]==name and limits==doc["budget"],"panel mismatch")
    audit = []
    for (kind,sign,bs,dt),rec in zip(jobs(name),doc["topology"],strict=True):
        demand(kind==rec["quantity"] and sign==rec["sign"] and
               bs.pair()==rec["s"] and dt.pair()==rec["t"],"topology test changed")
        audit_partition(rec["cells"],bs,dt)
        slack = min((box(z["bound"])*sign).lo for z in rec["cells"])
        demand(slack>0,"uncertain topology")
        audit.append(dict(quantity=kind,sign=sign,cells=len(rec["cells"]),margin=fmt(slack)))
    areas = []
    if name!="core":
        areas.append(("field",ALL,ALL))
        if name=="cap":
            b = rescale(I(scaled(".246")).inv(),*axes(name)[:2])
            areas.append(("extended_field",I(S,b.hi),I(-S,scaled("-.8"))))
    fields = []
    for (key,bs,dt),rec in zip(areas,doc["coverage"],strict=True):
        x_end = scaled("1.2" if name=="cap" else "1.45")
        demand(key==rec["key"] and scaled(rec["error"])==scaled(limits[key]) and
               rec["s"]==bs.pair() and rec["t"]==dt.pair() and
               scaled(rec["x_end"])==x_end,"field test changed")
        audit_partition(rec["cells"],bs,dt)
        counts,margins = Counter(),{}
        def update(k,value):
            lower = scaled(value)
            demand(lower>0,"nonpositive "+k)
            margins[k]=min(lower,margins.get(k,lower))
        for row in rec["cells"]:
            if "negative" in row:
                demand(key=="field" and scaled(row["negative"])<0,"negative-only tile")
                counts["negative"] += 1
                continue
            update("a",row["a_lower"])
            demand(16*scaled(row["a_lower"])**2*x_end>S**3,"field cutoff")
            counts["excluded"] += 1
            last = 0
            for tile in row["fields"]:
                x = box(tile["x"])
                demand(x.lo==last<x.hi,"incomplete field coverage")
                if "ring" in tile:
                    demand(name=="arm" and x.lo>0,"ring misuse")
                    update("ring",tile["ring"])
                    counts["periodic"] += 1
                else:
                    demand(set(tile["schur"])=={"det","trace","W","shift"},"missing Schur term")
                    for k,v in tile["schur"].items():
                        update(k,v)
                    counts["schur"] += 1
                last = x.hi
            demand(last==x_end,"uncovered tail")
        fields.append(dict(test=key,cells=len(rec["cells"]),counts=dict(counts),
                           minima={k:fmt(v) for k,v in margins.items()}))
    return dict(bounds=analytic.BLOCKS[name][:4],signs=audit,field_tests=fields)


def check_geometry(peak):
    demand(analytic.BLOCKS["cap"][:4]==(".247",".26",".12",".304") and
           analytic.BLOCKS["core"][:4]==(".185",".247",".12",".30") and
           analytic.BLOCKS["arm"][:4]==(".185",".26",".30",".39"),"parameter edges")
    def delta_at(panel,y):
        l,r = axes(panel)[2:]
        return (l+r+(r-l)*I(scaled(y)))/2
    core_end = delta_at("core","-.8")
    cap_end = delta_at("cap","-.8")
    demand(cap_end.lo>core_end.hi,"left seam")
    tp,dp = box(peak["T"]),box(peak["delta"])
    demand(scaled(".247")<tp.lo<=tp.hi<scaled(".26") and
           delta_at("cap","-.5").hi<dp.lo<=dp.hi<delta_at("cap",".2").lo,"peak outside convex band")
    demand(box(peak["normal_partial"]).hi<0 and box(peak["second"]).lo>0 and
           not box(peak["local"]["a4"]).sign() and box(peak["local"]["a6"]).lo>0,"fold signs")
    return dict(core_edge=core_end.pair(),extension_edge=cap_end.pair(),peak_T=tp.pair(),peak_delta=dp.pair())


def verified(path):
    doc = json.loads(path.read_bytes())
    demand((doc["seed"],doc["J"],doc["omega"])==(None,"-0.2","1"),"model mismatch")
    demand(doc["hashes"],"missing provenance")
    for name,value in doc["hashes"].items():
        item = (ROOT/name).resolve()
        demand(item.is_relative_to(ROOT) and sha(item)==value,"source drift "+name)
    return doc


def compute(base):
    files = []
    def require(name):
        src = base/(name+".json")
        files.append(src)
        return verified(src)
    ref = require("analytic")
    reports = {}
    for name in ("core","cap","arm"):
        ana = analytic.panel(name,analytic.BLOCKS[name])
        demand(ref["panels"][name]==json.loads(json.dumps(ana)),"analytic proof mismatch")
        reports[name] = verify_tiles(name,require(name+"-proof"))
        if name=="core":
            require(name)
        else:
            folder = base/name
            meta = json.loads((folder/"nodes.json").read_bytes())
            sums = (folder/"SHA256SUMS").read_text().splitlines()
            demand({line.split()[1] for line in sums}==
                   {"nodes.jsonl.gz","nodes.json","status.json","stdout.log","stderr.log"},
                   "wrong transfer list")
            for row in sums:
                value,item = row.split()
                demand(value==sha(folder/item),"transfer drift")
            demand(meta["source"]==nodes.sources() and meta["sha256"]==sha(folder/"nodes.jsonl.gz")
                   and meta["panel"]==name,"worker source mismatch")
            demand(json.loads((folder/"status.json").read_bytes())["exit"]==0,"worker failure")
    cert = OLD/"certificate.json"
    files.append(cert)
    peak = json.loads(cert.read_bytes())["folds"]["peak"]
    geom = check_geometry(peak)
    sections = require("sections")
    csv = ROOT/sections["csv"]
    demand(hashlib.sha256(csv.read_bytes().replace(b"\r\n",b"\n")).hexdigest()==sections["csv_lf"],
           "historical table changed")
    earlier = 0
    demand(len(sections["rows"])==9,"section count")
    for r in sections["rows"]:
        t = box(r["T"])
        distance = I(scaled(r["delta"]))-box(peak["delta"])
        demand(scaled(".185")<t.lo<t.hi<scaled(".26") and
               box(r["curve_slope"]).sign()==-distance.sign()!=0 and box(r["a6"]).lo>0 and
               [box(p).sign() for p in r["signs"]]==[-1,1],"root check")
        if r["historical"]:
            pair = box(r["historical"])
            demand(pair.lo<t.lo and pair.hi>t.hi,"previous bracket")
            earlier += 1
    demand(earlier==7,"incomplete comparison")
    for name in ("independent","projection"):
        require(name)
    next_term = require("next-width")
    improved = 0
    for label in ("peak","touch"):
        for comparison in next_term[label]["comparisons"]:
            e1,e2,e3 = [box(comparison["relative_"+s]) for s in ("first","second","third")]
            def closer(new,old):
                return old.sign()!=0 and new.mag()<min(abs(old.lo),abs(old.hi))
            if closer(e2,e1) and closer(e3,e2):
                improved += 1
    demand(improved==11,"width comparison")
    files.append(Path(__file__).resolve())
    return dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                seed=None,J="-0.2",omega="1",T=[".185",".26"],delta=[".12",".39"],
                hashes={p.relative_to(ROOT).as_posix():sha(p) for p in files},
                panels=reports,seams=geom,earlier_brackets=earlier,improved=improved)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = compute(args.input.resolve())
    for name,record in result["panels"].items():
        print(name,sum(z["cells"] for z in record["signs"]),
              [a["counts"] for a in record["field_tests"]])
    write(args.output,result)
