"""Replay isothermal scans. The command line reproduces the four T=.255 cases.

No minimization or assumption about the sign of a4 enters the field-grid replay.
Pauli Hs=J sum zz + Delta/2 sum z + h/2 sum x, h=4g phi, kB=hbar=omega=1.
"""
import argparse
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import subprocess

from ft_tc_main_slice import sha256
from ft_tc_main_slice_report import verify_provenance
from ft_tc_transfer_precision import intercept
from ft_tc_transfer_report import audit_case, read, require
from ft_tc_transfer_slice import diagnostics, g_equal, nonzero

ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT/"results"/"runs"
PRIOR = RUNS/"2026-12-18-ft-tc-transfer-near"
BATCH = RUNS/"2026-12-22-ft-tc-T0255"
T = .255


def precision_replay(row, center, zero):
    """Rebuild all three extrapolations from the 45-digit fixed-M records."""
    with localcontext() as ctx:
        ctx.prec = 45
        h, off = Decimal(row["h"]), Decimal(row["offset"])
        g = Decimal(str(center)) + off
        cost = h*h/(16*g*g)
        require(cost == Decimal(row["cost"]), "incorrect precision cost")
        diffs = {m: Decimal(row["values"][str(m)]["f"])-Decimal(zero[str(m)])
                 for m in range(5, 13)}
        out = []
        for a, b in ((5, 11), (6, 12), (5, 12)):
            v = cost+intercept({m:diffs[m] for m in range(a, b+1)})
            require(v == Decimal(row["D"][f"{a}-{b}"]), "precision drift")
            out.append(float(v))
        return out


def signed_test(diag, expected, decimal_values):
    """Sign at the resolved nonzero branch. Offset zero is never a sign test."""
    if not diag["resolved"] or expected*diag["values"]["main"] <= 0:
        return False
    return all(expected*x > 0 and abs(x-diag["values"]["main"]) <= diag["resolution"]
               for x in decimal_values)


def sample_only_deficit(data, case):
    """A raw grid minimum is not an optimized coexistence candidate.

    In a local-centred scan all windows can undershoot by roundoff at
    different sampled h. Preserve this as unresolved for independent replay.
    Never suppress validation of an interior minimum or onset-centred run.
    """
    gl = data["g_local"]
    return (case.get("center") == "local" and data["center"] == gl and
            data["onset_check"] is None and all(
                s["onset"] < gl and s["equal"]["best"]["kind"] == "sample"
                for s in data["scans"].values()))


def assess(data, cfg, case, precision):
    scans = data["scans"]
    center, gl = data["center"], data["g_local"]
    a = data["coefficients"]
    floor, h0 = cfg["diagnostic_floor_D"], cfg["h_floor"]
    require(cfg["min_ratio"] == 10 and floor == 1e-12 and h0 == .003, "gate changed")
    require(len(scans) == 3 and abs(a["a2"]+1/(16*gl**2)) < 1e-12, "threshold")
    require(precision["center"] == str(center) and
            float(precision["T"]) == data["T"] == a["T"] == case["T"], "precision center or T")
    require(tuple(data["transfer"]["params"]) == (a["T"], a["J"], a["Delta"]) ==
            (case["T"], cfg["J"], cfg["Delta"]), "transfer model mismatch")
    prec = {}
    for row in precision["results"]:
        key = (float(row["offset"]),float(row["h"]))
        prec[key] = precision_replay(row, center, precision["f0"])

    # Distinguish the point where a finite-h minimum first wins from its
    # mathematical continuation as a metastable local minimum.
    onset = {k:x["onset"] for k,x in scans.items()}
    grid_only = sample_only_deficit(data, case)
    first = all(x < gl for x in onset.values()) and not grid_only
    unresolved = []
    def test(ok, reason):
        if not ok:
            unresolved.append(reason)

    test(not grid_only, "sampled deficit without interior coexistence minimum")
    test(grid_only or first or all(x == gl for x in onset.values()), "onset windows disagree")
    test(center == onset["fine"], "chosen center differs from global onset")
    curve = []
    for idx, off in enumerate(case["offsets"]):
        tracks = [s["fixed_g"][idx] for s in scans.values()]
        for r in tracks:
            require(r["branch"] == nonzero(r, h0), "stationary branch mismatch")
            if off <= 0:
                test(r["best"]["value"] >= -floor, f"earlier minimum at {off}")
        f = scans["fine"]["fixed_g"][idx]
        b = f["branch"]
        curve.append(dict(offset=off, best_phi=f["best"]["h"]/(4*f["g"]),
                          best_D=f["best"]["value"], branch_phi=b["h"]/(4*f["g"]) if b else None,
                          branch_D=b["value"] if b else None))

    depth, jump = None, None
    if first:
        check = data["onset_check"]
        require(check is not None and check["h"] == scans["fine"]["equal"]["best"]["h"],
                "missing coexistence candidate")
        h = check["h"]
        jump = h/(4*center)
        depths = {k:gl-g_equal(h, x, 1.) for k,x in check["df"].items()}
        depth = diagnostics(cfg, depths, max(abs(x-center) for x in onset.values()),
                            8*center**3*floor/(h*h))
        require(depth == check["depth"], "depth replay")
        test(depth["resolved"] and min(depths.values()) > 0, "depth unresolved")
        test(all(s["equal"]["best"]["kind"] == "interior" for s in scans.values()),
             "finite minimum not interior")
        test((0.,h) in prec and max(map(abs,prec[0.,h])) <= floor, "coexistence precision")
    else:
        test(a["a4"] > 0 and center == gl, "no ordinary continuous local onset")
        test((0.,h0) in prec, "no precision floor")
        for (off, h), values in prec.items():
            if off <= 0:
                test(min(values) >= -floor, "precision found a lower state")
                if off == 0 and h == h0:
                    test(min(values) > 0, "floor sign")

    probes, amps = [], []
    require([p["offset"] for p in data["probes"]] == case["probes"], "probe mismatch")
    for p in data["probes"]:
        off = p["offset"]
        if "unresolved" in p:
            unresolved.append(f"missing branch at {off}")
            continue
        idx = case["offsets"].index(off)
        branches = {k:s["fixed_g"][idx]["branch"] for k,s in scans.items()}
        require(branches == p["tracks"] and branches["fine"]["h"] == p["h"], "track mismatch")
        g, h = center+off, p["h"]
        # Match run_case's power and rounding exactly, including near cancellation.
        cost = cfg["omega"]*h*h/(16*g**2)
        vals = {k:v+cost for k,v in p["df"].items()}
        drift = max(abs(b["value"]-branches["fine"]["value"]) for b in branches.values())
        d = diagnostics(cfg, vals, drift, floor)
        require(d == p["D"], "diagnostic drift")
        checks = prec.get((off,h), [])
        if off:
            if first or off == min(case["probes"]):
                test(len(checks) == 3, "missing high precision probe")
            test(signed_test(d, -1 if off>0 else 1, checks), f"unresolved D at {off}")
            if off > 0:
                for k,s in scans.items():
                    best = s["fixed_g"][idx]["best"]
                    test(best["h"] >= h0 and abs(best["value"]-branches[k]["value"]) <= floor,
                         f"branch not global at {off}")
                if not first:
                    amps.append(h/math.sqrt(off/(16*gl**3*a["a4"])))
        else:
            test(abs(vals["main"]) <= floor and first and abs(h/(4*g)-jump) < .0001,
                 "jump mismatch")
        probes.append(dict(offset=off,h=h,phi=h/(4*g),D=vals["main"],resolution=d["resolution"],
                           ratio=d["ratio"] if off else None, decimal=checks))
    if not first:
        phis = [p["phi"] for p in probes]
        test(len(amps) >= 3 and all(x < y for x,y in zip(phis,phis[1:])),
             "no decreasing displacement toward threshold")
    else:
        test(any(p["offset"] < 0 for p in probes) and any(p["offset"] > 0 for p in probes)
             and any(p["offset"] == 0 for p in probes), "two-sided check incomplete")

    # Prediction at sixth order, kept out of the finite-field decision.
    sextic = None
    if a["a4"] < 0 and a["a6"] > 0:
        r = a["a4"]**2/(4*a["a6"])
        g6 = 1/(4*math.sqrt(r-a["a2"]))
        phi6 = math.sqrt(-a["a4"]/(2*a["a6"]))/(4*g6)
        sextic = dict(g=g6, depth=gl-g6, jump=phi6)
    return dict(delta=cfg["Delta"],T=case["T"],center=center,g_local=gl,a4=a["a4"],a6=a["a6"],sextic=sextic,
                order="unresolved" if unresolved else ("first" if first else "continuous"),
                issues=unresolved, jump=jump, depth=depth, probes=probes, continuity_ratio=amps,
                equilibrium=curve, onset=onset,
                precision_min_at_nonpositive=min(min(v) for (off,_),v in prec.items() if off<=0))


def replay(folder, delta, temperature=T):
    run = folder/"run"
    status, audit = read(run/"status.json"), read(folder/"audit.json")
    meta = status["provenance"]
    require(status["status"] == "complete" and audit["status"] == "passed", "incomplete run")
    require(sha256(run/"status.json") == audit["input"], "status digest")
    require(sha256(folder/"precision.json") == audit["precision"], "precision digest")
    require({"calibration.json", f"T{temperature:.6f}.json"} <= status["sha256"].keys(),
            "missing input digest")
    for name,digest in status["sha256"].items():
        require(sha256(run/name) == digest, "mismatched input "+name)
    cfg = status["config"]
    require((cfg["Delta"],cfg["J"],cfg["omega"]) == (delta,-.2,1.), "wrong model")
    name = meta["config_name"]
    require(name == Path(name).name and cfg == read(ROOT/"code/configs"/name), "wrong config")
    verify_provenance(meta,ROOT,name)
    precision = read(folder/"precision.json")
    require(precision["precision"] == 45 and precision["scan_status_sha256"] == audit["input"],
            "wrong precision input")
    verify_provenance(dict(code_version=precision["code_version"],config_sha256=meta["config_sha256"],
                           source_sha256={"ft_tc_transfer_precision.py":precision["source_sha256"]}),
                      ROOT, name)
    idx, = [i for i,c in enumerate(cfg["cases"]) if c["T"] == temperature]
    case = cfg["cases"][idx]
    cal = [r for r in read(run/"calibration.json")[idx] if "error" in r]
    require(len(cal)==10 and all(abs(r["error"]) <= r["tol"] for r in cal), "calibration")
    data = read(run/f"T{temperature:.6f}.json")
    corrections = []
    grid = audit_case(cfg,case,data,corrections)
    require(len(grid)==audit["main_field_counts"][idx], "field count")
    result = assess(data,cfg,case,precision["cases"][idx])
    result.update(input=str(folder.relative_to(ROOT).as_posix()),version=meta["code_version"],
                  status_sha256=audit["input"],audit_sha256=sha256(folder/"audit.json"),
                  fields=len(grid),corrections=corrections)
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    out = ap.parse_args().output
    rows = []
    for d in (15,20,25,30):
        data = replay(PRIOR if d==20 else BATCH/f"D{d:03}", d/100)
        print(d,data["order"],data["issues"],data["center"],data["jump"],data["continuity_ratio"])
        rows.append(data)
    doc = dict(seed=None,source_sha256=sha256(Path(__file__)),
               base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
               rows=rows)
    with out.open("x",encoding="utf-8",newline="\n") as f:
        json.dump(doc,f,allow_nan=False,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
