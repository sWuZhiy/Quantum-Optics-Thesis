"""Bracket the first-order interval from sampled full-field onsets.

The width comparison presumes one connected interval at each temperature.
These are sampling brackets, not confidence intervals or certified bounds.
"""
import argparse
from decimal import Decimal
import json
from pathlib import Path

from ft_tc_isotherm import BATCH, PRIOR, ROOT, RUNS, read, replay, require, sha256


NEW = RUNS/"2027-01-01-ft-tc-width"
VERSION = "26d0df72436a8ec870742a6ba0d77ae79a518004"
LOCAL = RUNS/"2026-12-22-ft-tc-quartic-mechanism"/"mechanism.json"


def interval(rows):
    """Use only resolved orders, with a continuous point on each flank."""
    require(len({r["T"] for r in rows}) == 1, "need one temperature")
    points = {Decimal(str(r["delta"])): r["order"] for r in rows}
    require(len(points) == len(rows), "duplicate longitudinal field")
    require(set(points.values()) <= {"first", "continuous", "unresolved"}, "unknown order")
    inner = [d for d, order in points.items() if order == "first"]
    require(inner, "no resolved first-order sample")
    a, b = min(inner), max(inner)
    outer = [d for d, order in points.items() if order == "continuous"]
    require(not any(a < d < b for d in outer), "disconnected first-order samples")
    lo, hi = [d for d in outer if d < a], [d for d in outer if d > b]
    require(lo and hi, "missing continuous flank")
    l, r = max(lo), min(hi)
    return dict(T=rows[0]["T"], left=[float(l), float(a)], right=[float(b), float(r)],
                width=[float(b-a), float(r-l)],
                unresolved=sorted(float(d) for d, v in points.items() if v == "unresolved"))


def compare(cold, warm):
    require(cold["T"] < warm["T"], "temperatures out of order")
    margin = Decimal(str(cold["width"][0])) - Decimal(str(warm["width"][1]))
    return dict(single_interval_assumed=True, sampling_margin=float(margin),
                narrower=margin > 0, left_moves_in=warm["left"][0] > cold["left"][1],
                right_moves_in=warm["right"][1] < cold["right"][0])


def evaluate():
    rows = [replay(PRIOR if d == 20 else BATCH/f"D{d:03}", d/100) for d in (15, 20, 25, 30)]
    rows.append(replay(RUNS/"2026-12-18-ft-tc-transfer-bracket", .2, .257))
    for t, fields in [(255, (165, 175, 252, 260)), (257, (190, 225, 237))]:
        for d in fields:
            name = f"T{t}-D{d}"
            folder = NEW/name
            progress = read(folder/"progress.json")
            require(progress["phase"] == "complete" and progress["exit"] == 0 and
                    progress["name"] == name, f"incomplete job {name}")
            row = replay(folder, d/1000, t/1000)
            require(row["version"] == VERSION, f"unexpected scan version for {name}")
            rows.append(row)
    rows.sort(key=lambda r: (r["T"], r["delta"]))
    bands = [interval([r for r in rows if r["T"] == t]) for t in (.255, .257)]
    comparison = compare(*bands)

    # Only now compare with the prior zero-field predictions.
    local = read(LOCAL)
    require(local["model"] == dict(J=-.2, omega=1, h_over_g_phi=4, profile_T=.255), "model")
    for band in bands:
        pred, = [p for p in local["fold"] if p["T"] == band["T"]]
        band["zero_field"] = {key: pred[key] for key in ("left", "right", "width")}
        band["prediction_inside"] = {
            key: band[key][0] <= pred[key] <= band[key][1] for key in band["zero_field"]}

    src = Path(__file__).resolve()
    return dict(seed=None, source_sha256={p.name: sha256(p) for p in
                (src, src.with_name("ft_tc_isotherm.py"))},
                prediction_input=LOCAL.relative_to(ROOT).as_posix(), prediction_sha256=sha256(LOCAL),
                intervals=bands, comparison=comparison, rows=rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, required=True)
    out = ap.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    doc = evaluate()
    with out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(doc, f, allow_nan=False, indent=2)
        f.write("\n")
    for r in doc["rows"]:
        print(r["T"], r["delta"], r["order"], r["issues"])
    for band in doc["intervals"]:
        print(band)
    print(doc["comparison"])


if __name__ == "__main__":
    main()
