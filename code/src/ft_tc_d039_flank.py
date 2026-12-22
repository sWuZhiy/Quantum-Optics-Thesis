"""Follow-up low-g metastable probes, reusing the audited D039 field mesh."""
import argparse
import json
import os
from decimal import localcontext
from pathlib import Path
import subprocess
import time

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"

from ft_tc_transfer_precision import check
from ft_tc_transfer_report import audit_case
from ft_tc_transfer_slice import Chain
from ft_tc_transfer_slice import (check_field, diagnostics, nonzero, retain_grid_minimum,
                                  sampled_minima, sha256, verify_provenance, write_json)

OFFSETS = (-1.25e-8, -1e-8)


def assess(cfg, tracks, values, best):
    fine = tracks["fine"]
    drift = max(abs(pt["value"] - fine["value"]) for pt in tracks.values())
    diag = diagnostics(cfg, values, drift, cfg["diagnostic_floor_D"])
    return dict(diagnostic=diag, passes=bool(diag["resolved"] and values["main"] > 0 and
                all(v >= -cfg["diagnostic_floor_D"] for v in best)))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, required=True)
    out = ap.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    src = Path(__file__).resolve().parent
    root = src.parents[1]
    base = root/"results/runs/2026-12-19-ft-tc-transfer-bracket-D039"
    run = base/"run"
    read = lambda p: json.loads(p.read_text(encoding="utf-8"))
    status, audit = read(run/"status.json"), read(base/"audit.json")
    cfg = status["config"]
    if (status["status"] != "complete" or audit["status"] != "passed"
            or sha256(run/"status.json") != audit["input"]
            or any(sha256(run/f) != digest for f, digest in status["sha256"].items())):
        raise ValueError("unverified parent run")
    meta = status["provenance"]
    verify_provenance(meta, root, meta["config_name"])
    case = cfg["cases"][0]
    data = read(run/"T0.185371.json")
    audit_case(cfg, case, data)
    if data["transfer"]["params"] != [.185371, -.2, .39] or cfg["omega"] != 1:
        raise ValueError("wrong model")
    chain = Chain(cfg, *data["transfer"]["params"], time.monotonic()+900)
    for h, m, f, steps, err in data["transfer"]["rows"]:
        chain.cache.setdefault(h, {})[m] = [f, steps, err]
    old = {(h,m) for h, vals in chain.cache.items() for m in vals}
    points, fields = [], []
    for off in OFFSETS:
        g = data["center"] + off
        upper = 4*g*g
        results = {}
        for spec in cfg["scans"]:
            name = spec["name"]
            n = 60 * spec["level"]
            grid = {h for h in data["scans"][name]["grid"] if h < upper}
            grid.update(.025+.030*i/n for i in range(n+1))
            grid.add(upper)

            def objective(h):
                return h*h/(16*g*g) + chain.delta_f(h, spec["window"])

            rec = sampled_minima(objective, sorted(grid), spec["h_tol"])
            for pt in rec["candidates"]:
                pt["phi"] = pt["h"]/(4*g)
            rec.update(g=g, offset=off, upper=upper, branch=nonzero(rec, cfg["h_floor"]))
            retain_grid_minimum(rec)
            results[name] = rec
        tracks = {k: r["branch"] for k,r in results.items()}
        point = dict(offset=off, g=g, scans=results, passes=False)
        points.append(point)
        if any(b is None for b in tracks.values()):
            point["unresolved"] = "missing branch"
            continue
        h = tracks["fine"]["h"]
        chk = check_field(chain, h, data["normal_nlce"])
        values = {k: x+h*h/(16*g*g) for k,x in chk["df"].items()}
        point.update(probe=chk, **assess(cfg, tracks, values,
                                       [r["best"]["value"] for r in results.values()]))
        fields.append(("flank", h, off))
        print(off,h,values,point["diagnostic"]["ratio"],flush=True)
    with localcontext() as ctx:
        ctx.prec = 45
        precise = check(data, cfg, fields)
    for row in precise["results"]:
        pt = next(p for p in points if p["offset"] == float(row["offset"]))
        diag = pt["diagnostic"]
        pt["passes"] &= all(float(v)>0 and abs(float(v)-diag["values"]["main"])
                            <= diag["resolution"] for v in row["D"].values())
    rows = [row for row in chain.export()["rows"] if tuple(row[:2]) not in old]
    result = dict(version=subprocess.check_output(["git","rev-parse","HEAD"],cwd=root,
                                                  text=True).strip(), seed=None,
                  source={p.name:sha256(p) for p in src.glob("ft_tc_*.py")
                          if p.name in meta["source_sha256"] or p.name in
                          [Path(__file__).name,"ft_tc_transfer_report.py","ft_tc_transfer_precision.py"]},
                  parent_audit=sha256(base/"audit.json"), parent_input=audit["input"],
                  center=data["center"], results=points, precision=precise, new_rows=rows)
    out.parent.mkdir(parents=True, exist_ok=True)
    write_json(out, result)
    print("passes", [pt["passes"] for pt in points])


if __name__ == "__main__":
    main()
