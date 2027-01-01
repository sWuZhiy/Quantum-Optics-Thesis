"""Audit the strong-section provenance and replay deterministic reductions.

The primary spectra, integer traces and window node tables are hashed
inputs. --replay repeats the analysis from those inputs. It is a test of
reproducibility, not independent verification of the mathematical proof.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from importlib import import_module
import json
from pathlib import Path

from ft_tc_global_report import sha, write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified


REDUCTIONS = ("window","window-fold","moments8","moments9","moments10","peaks9","peaks10",
              "trade9","trade10","join9","join10","size","size_bins","size_mean","size_slope",
              "thermometry","discrimination","cold_variance","curves")


def rebuild(job):
    folder,k=job
    data=verified(folder/(k+".json"))
    tag=k.replace("-","_").rstrip("0123456789")
    args=[folder]
    if tag in ("peaks","trade","join","moments"):
        order=int(k[len(tag):])
        if tag=="moments" and order==10:
            tag="conditioned"
        else:
            args.append(order)
            if tag=="moments":
                args.append(data["workers"])
    elif tag in ("size","size_bins"):
        args=[folder.parent/"2027-01-01-ft-tc-deep",[folder/"peaks9.json"]]
    out=import_module("ft_tc_strong_"+tag).run(*args)
    # Commit and interpreter metadata can change on a clean checkout.
    def result(v):
        return {j:a for j,a in v.items() if j not in ("base","python")}
    candidate=json.loads(json.dumps(result(out),allow_nan=False))
    demand(candidate==result(data),"replay mismatch "+k+" "+
           str([key for key in candidate if candidate[key]!=data.get(key)]))
    print("verified",k,flush=True)
    return k


def run(folder,replay=False):
    files=[]
    for name in (*REDUCTIONS,"plot","cold"):
        path=folder/(name+".json")
        d=verified(path)
        demand(d["passed"],name)
        files.append(path)
        if name=="plot":
            image=folder/d["image"]
            demand(sha(image)==d["sha256"],"figure")
            files.append(image)
    nodes=sorted(f for f in folder.glob("window-*.json") if f.stem!="window-fold")
    demand(len(nodes)==9,"thermal panels")
    for p in nodes:
        verified(p)
        files.append(p)
    jobs={}
    for f in sorted((folder/"worker").glob("*/status.json")):
        q=json.loads(f.read_bytes())
        kind="trace" if "n" in q else "signal"
        result=f.with_name(kind+".json")
        data=verified(result)
        demand(q["phase"]=="complete" and q["exit"]==0 and q["hash"]==sha(result) and
               q["sha256"]==data["hashes"]["code/src/ft_tc_strong_"+kind+".py"],"worker status")
        jobs[f.parent.name]=kind
        files.extend((result,f))
    demand(len(jobs)==13 and list(jobs.values()).count("trace")==7,"worker coverage")
    files.extend(sorted((folder/"worker").glob("*.ps1")))
    completed=[]
    if replay:
        with ProcessPoolExecutor(max_workers=2) as pool:
            completed=list(pool.map(rebuild,[(folder,k) for k in REDUCTIONS]))
    return dict(**provenance(("strong_audit","strong_launch","strong_dispatch","global_report",
                           "upper_join","scale_field","open_trace"),files),passed=True,
                replayed=completed,worker_inputs=jobs,nodes=[p.name for p in nodes],
                scope="Saved inputs and deterministic reductions. Worker solvers are not repeated.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--replay",action="store_true")
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve(),args.replay))
