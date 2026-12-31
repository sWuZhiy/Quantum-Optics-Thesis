"""Compare measured onsets with the local sextic and the peak expansion.

This is a secondary analysis of resolved first-order samples only.
The predictions never select the field minimum, the order or the brackets.
"""
import argparse
import math
import json
from pathlib import Path

from ft_tc_sextic_infinite import infinite_coefficients
from ft_tc_width import LOCAL, ROOT, read, require, sha256


def peak_prediction(peak, slope, temperature, delta):
    distance = peak["T"] - temperature
    excess = distance - peak["curvature_half"]*(delta - peak["delta"])**2
    if excess <= 0:
        return None
    return math.sqrt(slope*excess)


def displacement(scan):
    best = scan["equal"]["best"]
    require(best["kind"] == "interior" and best["value"] == scan["onset"], "no finite coexistence")
    return best["h"]/(4*scan["onset"])


def evaluate(summary):
    data = read(summary)
    peak = read(LOCAL)["peak_checks"][-1]
    require(data["inputs"][LOCAL.relative_to(ROOT).as_posix()] == sha256(LOCAL),
            "changed peak data")
    c = infinite_coefficients(peak["T"], -.2, peak["delta"])
    gp = 1/(4*math.sqrt(-c["a2"]))
    slope = peak["a4_T"]/(32*gp**2*c["a6"])
    rows = []
    for row in data["rows"]:
        if row["order"] != "first":
            continue
        t, d = row["T"], row["delta"]
        folder = ROOT/row["input"]/"run"
        file = folder/f"T{t:.6f}.json"
        require(sha256(folder/"status.json") == row["status_sha256"] and
                sha256(file) == read(folder/"status.json")["sha256"][file.name], "changed grid")
        scans = read(file)["scans"]
        jumps = {name: displacement(s) for name, s in scans.items()}
        phi = jumps["fine"]
        require(phi == row["jump"] and phi > 0, "wrong jump")
        approx = peak_prediction(peak, slope, t, d)
        sixth = row["sextic"]["jump"] if row["sextic"] else None
        rows.append(dict(T=t, delta=d, phi=phi, windows=jumps,
                         max_relative_drift=max(abs(v/phi-1) for v in jumps.values()),
                         local6=sixth, peak_prediction=approx,
                         relative_to_local6=phi/sixth-1 if sixth else None,
                         relative_to_peak=phi/approx-1 if approx else None))
    src = Path(__file__).resolve()
    return dict(seed=None, summary_sha256=sha256(summary), peak_sha256=sha256(LOCAL),
                source_sha256={p.name: sha256(p) for p in (src, src.with_name("ft_tc_sextic_infinite.py"),
                                                           src.with_name("ft_tc_landau_paths.py"))},
                peak_g=gp, peak_a6=c["a6"], slope=slope, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = evaluate(args.summary)
    with args.output.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, allow_nan=False, indent=2)
        f.write("\n")
