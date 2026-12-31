"""Combine field scans and sign enclosures for the component through Delta=.213.

Only the negative-a4 core is certified. Upper limits depend on numerical
continuous-onset checks. All chord comparisons use rational arithmetic.
"""
import argparse
from fractions import Fraction
from itertools import combinations, pairwise
import json
import math
from pathlib import Path
import subprocess

from ft_tc_bend_scans import JOBS
from ft_tc_enclosure import I, scaled
from ft_tc_series import SERIES, compatibility
from ft_tc_sextic_box import sextic_box
from ft_tc_width import ROOT, RUNS, read, require, sha256, interval, source_encodings

BEND = RUNS/"2027-01-01-ft-tc-bend"
CERT = RUNS/"2027-01-01-ft-tc-enclosure"/"certificate.json"
OLD_SHA = "ca88317a6854fb4c69a3ee1bf3b26ebfacaecc425ca0da72e3d4c2b8c1c3afcb"


def q(value):
    return Fraction(str(value))


def chord(a, mid, b):
    """Maximum attainable intermediate width for any affine function."""
    x = (q(mid["T"])-q(a["T"]))/(q(b["T"])-q(a["T"]))
    require(0 < x < 1, "unordered temperatures")
    limit = (1-x)*q(a["width"][1])+x*q(b["width"][1])
    raw, core = q(mid["width"][0])-limit, q(mid["core_lower"])-limit
    return dict(T=[r["T"] for r in (a, mid, b)], upper=float(limit),
                sample_margin=float(raw), core_margin=float(core),
                excludes_by_samples=raw > 0, excludes_by_core=core > 0)


def constrain(rows, line):
    band = interval(rows)
    require(line["variable"] == "delta" and q(line["T"]) == q(band["T"]), "wrong line")
    require([r["orientation"] for r in line["roots"]] == [-1, 1], "not two simple roots")
    (l0, l1), (r0, r1) = [list(map(q, r["bracket"])) for r in line["roots"]]
    require([l1,r0] == list(map(q, line["negative"])) and l1 < q(.213) < r0,
            "missing common negative core")
    require([r0-l1,r1-l0] == list(map(q, line["width"])), "inconsistent width")
    for row in rows:
        d = q(row["delta"])
        if row["order"] == "first":
            require(l1 <= d <= r0, "first sample not certified in this component")
        elif row["order"] == "continuous":
            require(d < l0 or d > r1, "continuous sample conflicts with certified core")
    require(q(band["width"][0]) <= r0-l1 <= r1-l0 <= q(band["width"][1]), "width mismatch")
    # A conservative lower bound at 12 decimal places. Re-read its decimal
    # representation when evaluating the chord, never round an endpoint up.
    truncated = (10**12*(r0-l1)//1)/10**12
    require(q(truncated) <= r0-l1, "inward rounding")
    band.update(core_lower=truncated, zero_field=dict(width=float((r0+r1-l0-l1)/2),
                left=line["roots"][0]["bracket"], right=line["roots"][1]["bracket"]))
    return band


def audit(row):
    """Independently check archived coefficients at exact decimal coordinates."""
    vals = sextic_box(I(scaled(str(row["T"]))), I(scaled(str(row["delta"]))))
    errors = {}
    for name in ("a4", "a6"):
        a, b = map(q, vals[name].pair())
        error = max(abs(q(row[name])-x) for x in (a, b))
        require(error < q("1e-10"), "coefficient replay drift")
        errors[name] = float(error)
    return dict(T=row["T"], delta=row["delta"], discrepancies=errors,
                enclosure={k: v.pair() for k,v in vals.items()})


def fixed_field(r):
    result = dict(T=r["T"], order=r["order"], jump=None, local6=None,
                  ratio_min=min(p["ratio"] for p in r["probes"] if p["offset"] and p["ratio"] is not None))
    if r["order"] == "first":
        require(r["jump"] > 0 and r["sextic"]["jump"] > 0, "missing jump")
        result.update(jump=r["jump"], local6=r["sextic"]["jump"], g=r["center"],
                      depth=r["depth"]["values"]["main"], depth_ratio=r["depth"]["ratio"],
                      relative_jump=r["jump"]/r["sextic"]["jump"]-1)
    return result


def evaluate():
    prior, fresh = SERIES/"summary.json", BEND/"scans.json"
    require(sha256(prior) == OLD_SHA, "old sample set changed")
    cert, new = read(CERT), read(fresh)
    for group in (cert["source"], new["source_sha256"]):
        for name, digest in group.items():
            src = Path(__file__).with_name(name)
            require(digest in source_encodings(src), "source drift: "+name)
    rows = read(prior)["rows"] + new["rows"]
    require(len(rows) == len({(r["T"], r["delta"]) for r in rows}) == 30, "duplicate sample")
    require({(r["T"],r["delta"]) for r in new["rows"]} == {(t,d) for t,d,_ in JOBS.values()},
            "incorrect new coordinates")
    anchor, = [v for v in cert["verticals"] if q(v["delta"]) == q(".213")]
    require(q(anchor["negative"][0]) <= q(".247") and q(anchor["negative"][1]) > q(".2572"),
            "missing vertical connection")
    bands = []
    for t in (.247, .253, .255, .256, .257):
        line, = [v for v in cert["lines"] if q(v["T"]) == q(t)]
        bands.append(constrain([r for r in rows if r["T"] == t], line))
    matched = [fixed_field(r) for r in sorted(rows,key=lambda r:r["T"]) if r["delta"] == .213]
    checks = [chord(*triple) for triple in combinations(bands, 3)]
    tight = [dict(T=r["T"], width=[r["core_lower"], r["width"][1]]) for r in bands]
    peak = cert["folds"]["peak"]
    tp, kappa = (float(sum(map(q, peak[k]))/2) for k in ("T","kappa"))
    for b in bands:
        w = 2*math.sqrt((tp-b["T"])/kappa)
        b["leading_width"] = w
        b["inside_sampling"] = b["width"][0] <= w <= b["width"][1]
        b["inside_tight"] = b["core_lower"] <= w <= b["width"][1]
    matched_first = [r for r in matched if r["order"] == "first"]
    src = Path(__file__).resolve()
    sources = [src, src.with_name("ft_tc_series.py")]
    return dict(seed=None, base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                hashes={p.relative_to(ROOT).as_posix():sha256(p) for p in [prior, fresh, CERT, *sources]},
                intervals=bands, matched=matched, chord_tests=checks, count=len(rows),
                unresolved=[[r["T"],r["delta"]] for r in rows if r["order"]=="unresolved"],
                fixed_local_peak=compatibility(tight, tp),
                leading_amplitude=2/math.sqrt(kappa),
                separated=all(a["width"][0] > b["width"][1] for a,b in pairwise(bands)),
                decreasing_jump=len(matched_first)>=2 and all(a["jump"]>b["jump"]
                    for a,b in pairwise(matched_first)),
                audit=[audit(r) for r in rows])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, required=True)
    out = ap.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    report = evaluate()
    with out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, allow_nan=False, indent=2)
        stream.write("\n")
    print(report["unresolved"], report["fixed_local_peak"])
