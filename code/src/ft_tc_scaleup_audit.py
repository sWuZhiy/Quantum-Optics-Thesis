"""Audit source/data hashes, stationary comparisons and optional local replays."""
import argparse
import json
import math
from pathlib import Path
from ft_tc_scale_field import provenance
from ft_tc_global_report import ROOT, sha, write
from ft_tc_open_trace import demand

SKIP = {"rings.json", "wide.json", "thermal/joint.json", "bound/shots.json", "audit.json"}


def same(a, b, key=""):
    if isinstance(a, dict):
        demand(set(a)==set(b), "schema "+key)
        for name in a:
            if name not in ("base","python"):
                same(a[name], b[name], key+"/"+name)
    elif isinstance(a, list):
        demand(len(a)==len(b), "shape "+key)
        for i,(v,w) in enumerate(zip(a,b,strict=True)):
            same(v,w,key+"/"+str(i))
    elif isinstance(a, float):
        demand(math.isclose(a,b,rel_tol=1e-9,abs_tol=2e-12),"drift "+key)
    else:
        demand(a==b, "drift "+key)


def run(folder, replay):
    paths = sorted(p for p in folder.rglob("*") if p.is_file() and p.suffix!=".md"
                   and p.relative_to(folder).as_posix() not in SKIP)
    checks = {}
    docs = {}
    figures = set()
    for path in paths:
        if path.suffix != ".json":
            continue
        z = json.loads(path.read_bytes())
        name = path.relative_to(folder).as_posix()
        docs[name] = z
        demand(z.get("passed",True) and z.get("phase","complete")=="complete", name)
        for k,h in z.get("hashes",{}).items():
            demand(checks.setdefault(k,h)==h,"inconsistent inputs "+k)
        for k,h in z.get("figures",{}).items():
            image = path.with_name(k)
            demand(sha(image)==h, "figure drift "+k)
            figures.add(image)
        if path.name=="status.json" and name.startswith("worker/"):
            demand(z["exit"]==0 and z["hash"]==sha(path.with_name("trace.json")),name)
    for k,h in checks.items():
        demand(sha(ROOT/k)==h,"hash drift "+k)
    demand(figures==set(folder.rglob("*.png")) and len(figures)==3,"incomplete image audit")
    sums = folder/"field"/"gaps"/"SHA256SUMS"
    for line in sums.read_text(encoding="utf-8").splitlines():
        h, name = line.split()
        demand(sha(sums.with_name(name))==h,"gap "+name)
    demand(len({z["base"] for z in docs.values()})==1,"mixed snapshots")
    demand(len(docs["field/audit.json"]["replayed"])==8,"field replay")
    for d in docs["bound/means.json"]["cases"]:
        label = d["delta"]
        for key, row in d["stations"].items():
            m = docs["thermal/mixture.json"]["cases"][label][key]["windows"]["original"]
            a = row["exact"]["designs"][0]
            demand(m["tau"]==float(a["tau"]) and m["threshold"]["N"]<a["best"]["N"],
                   "same-window bracket")
    done = []
    if replay:
        import ft_tc_scaleup_mix as mix
        import ft_tc_scaleup_corrected as corrected
        import ft_tc_scaleup_limit as limit
        import ft_tc_scaleup_axes as axes
        for name,fn,args in (("mixture",mix.run,(folder,)), ("corrected",corrected.run,(folder,)),
                             ("limit",limit.run,(folder,)), ("axes",axes.run,())):
            a = docs["thermal/"+name+".json"]
            b = json.loads(json.dumps(fn(*args)))
            same(a,b)
            done.append(name)
    return dict(**provenance(("scaleup_audit","global_report","scale_field","open_trace"),paths),
                passed=True, replay=done, input_files=len(paths), distinct_dependencies=len(checks),
                json_count=len(docs), figures_checked=len(figures),
                scope="Integrity of saved snapshot. Replays optional. No scientific accuracy inferred.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--replay",action="store_true")
    args=p.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    res = run(args.input.resolve(), args.replay)
    print(res["input_files"],res["distinct_dependencies"],res["replay"])
    write(args.output,res)
