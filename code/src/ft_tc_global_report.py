"""Full-field verification of FT-TC continuous samples and root boxes.

Uses the existing root isolation record. Root mode only asserts the
inequality at the actual root. Nonnegative mode is conditional on a4>=0.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import platform
import subprocess

from ft_tc_global import I, scaled, certify, demand

ROOT=Path(__file__).resolve().parents[2]
OLD=ROOT/"results/runs/2027-01-01-ft-tc-enclosure"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def jobs(stage):
    prior=json.loads((OLD/"certificate.json").read_text(encoding="utf-8"))
    small=json.loads((OLD/"pair.json").read_text(encoding="utf-8"))
    if stage=="continuous":
        for row in small["checks"][:13]:
            yield "sample",row["T"],row["delta"],"positive","0"
        groups=("verticals","lines")
        fold="peak"
    elif stage=="touch":
        for row in small["checks"][13:]:
            yield "low-control",row["T"],row["delta"],"positive","0"
        groups=("pocket","low")
        fold="touch"
    else:
        raise ValueError(stage)
    for key in groups:
        for line in prior[key]:
            for r in line["roots"]:
                tb=r["bracket"] if key in ("verticals","pocket") else [line["T"]]*2
                db=[line["delta"]]*2 if key in ("verticals","pocket") else r["bracket"]
                yield key,tb,db,"root","0"
    f=prior["folds"][fold]
    yield fold,f["T"],f["delta"],"root","0"
    if stage=="continuous":
        yield "peak-area",[".25746",".25751"],[".21293",".21307"],"nonnegative","0"
        yield "main-area",[".25725",".25728"],[".19995",".20005"],"nonnegative","0"
    else:
        for d in (".4001",".4002",".40024",".40025851"):
            yield "inside",[".12559936"]*2,[d]*2,"outside",".05"
        yield "touch-area",[".125599",".1256"],[".40025",".400267"],"nonnegative","0"


def compute(args):
    (name,t,d,mode,h0),deg=args
    row=certify(I(*map(scaled,t)),I(*map(scaled,d)),mode,h0,deg)
    row["source_label"]=name
    return row


def report(stage,workers,degree):
    src=Path(__file__).resolve()
    files=[src]+[src.with_name("ft_tc_"+s+".py") for s in
                ("global","open_trace","enclosure","sextic_box")]
    files += [OLD/"certificate.json",OLD/"pair.json"]
    hashes={p.relative_to(ROOT).as_posix():sha(p) for p in files}
    tasks=list(jobs(stage))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows=[]
        for row in pool.map(compute,[(j,degree) for j in tasks]):
            rows.append(row)
            print(row["source_label"],row["T"][0][:13],row["delta"][0][:13],
                  len(row["tiles"]),flush=True)
    demand(len(rows)==(32 if stage=="continuous" else 19),"missing inputs")
    demand(all(sha(ROOT/k)==v for k,v in hashes.items()),"source or input drift")
    return dict(stage=stage,seed=None, J="-0.2",omega="1",python=platform.python_version(),
                workers=workers,degree=degree,sha256=hashes,
                base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                rows=rows)


def write(out,data):
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(data,stream,allow_nan=False,indent=2)
        stream.write("\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage",choices=("continuous","touch"),required=True)
    ap.add_argument("--workers",type=int,default=2)
    ap.add_argument("--degree",type=int,default=40)
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,report(args.stage,args.workers,args.degree))
