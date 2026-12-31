"""Check a fixed-peak width prediction against four sampled isotherms.

The inputs are sampling brackets with a single connected first-order region
assumed on each isotherm. No fitted peak, extrapolated order or statistical
confidence interval is inferred from these brackets.
"""
import argparse
from itertools import combinations, pairwise
import hashlib
import json
import math
from pathlib import Path
import subprocess

from ft_tc_quartic_mechanism import quartic, root
from ft_tc_width import (LOCAL, NEW, ROOT, RUNS, compare, evaluate as replay_prior,
                         interval, read, refine_local, replay, require, sha256)

SERIES = RUNS/"2027-01-01-ft-tc-series"
VERSION = "a1571937ecfbb852ee0a472a6d74614e3fd91bfc"


def compatibility(bands, tp):
    """Intersect the constraints L_i <= A (tp-T_i)^alpha <= U_i."""
    points = [(tp-b["T"], *b["width"]) for b in bands]
    require(len(points) >= 2 and all(t > 0 and 0 < l <= u for t, l, u in points)
            and all(p[0] > q[0] for p, q in pairwise(points)), "invalid or unordered bands")
    bounds = []
    for (ti, li, ui), (tj, lj, uj) in combinations(points, 2):
        log_ratio = math.log(ti/tj)
        bounds.append((math.log(li/uj)/log_ratio, math.log(ui/lj)/log_ratio))
    lo, hi = max(p[0] for p in bounds), min(p[1] for p in bounds)

    def amplitude(alpha):
        lower = max(l/t**alpha for t, l, _ in points)
        upper = min(u/t**alpha for t, _, u in points)
        return dict(possible=lower <= upper, required_min=lower, allowed_max=upper)

    return dict(fixed_peak_T=tp, exponents=[lo, hi] if lo <= hi else None,
                square_root=amplitude(.5), linear=amplitude(1.))


def predictions(bands, peak):
    """Do not consult the local roots until all sampled widths are fixed."""
    tp, dp, k = (peak[key] for key in ("T", "delta", "curvature_half"))
    for band in bands:
        t = band["T"]
        left = root(lambda d: quartic(t, d), .13, dp)
        right = root(lambda d: quartic(t, d), dp, .31)
        w0 = 2*math.sqrt((tp-t)/k)
        band["zero_field"] = dict(left=left, right=right, width=right-left, quadratic_width=w0)
        band["inside"] = {key: band["width" if key == "quadratic_width" else key][0] <= v
                          <= band["width" if key == "quadratic_width" else key][1]
                          for key, v in band["zero_field"].items()}


def evaluate():
    prior = NEW/"summary.json"
    earlier = read(prior)
    for name, digest in earlier["source_sha256"].items():
        blob = subprocess.check_output(["git", "show", f"9c5c4af35b2a01d3faea41860aa4e1d4e7a76b44:code/src/{name}"],
                                       cwd=ROOT)
        require(hashlib.sha256(blob).hexdigest() == digest, "original replay source changed")
    # The newer reader also recognises a CRLF checkout of the decimal script.
    # Every numerical result, input hash and initial decision must still match.
    current = replay_prior()
    require(current == dict(earlier, source_sha256=current["source_sha256"]),
            "two-temperature replay drift")
    rows = earlier["rows"]
    for t, fields in [(253, (150, 160, 265, 275)), (256, (175, 185, 241, 250))]:
        for d in fields:
            name = f"T{t}-D{d}"
            folder = SERIES/"scans"/name
            state = read(folder/"progress.json")
            require((state["phase"], state["exit"], state["name"]) == ("complete", 0, name),
                    f"incomplete job {name}")
            r = replay(folder, d/1000, t/1000)
            require(r["version"] == VERSION, f"unexpected scan version for {name}")
            if d in (150, 275, 175, 250):
                refine_local(r, folder, folder/"supplement.json")
            print(name, r["order"], r["issues"], flush=True)
            rows.append(r)
    rows.sort(key=lambda r: (r["T"], r["delta"]))
    bands = [interval([r for r in rows if r["T"] == t]) for t in (.253, .255, .256, .257)]
    comparisons = [dict(cold=a["T"], warm=b["T"], **compare(a, b)) for a, b in pairwise(bands)]
    p = read(LOCAL)["peak_checks"][-1]
    peak = {k: p[k] for k in ("T", "delta", "curvature_half")}
    predictions(bands, peak)
    tests = compatibility(bands, peak["T"])
    src = Path(__file__).resolve()
    sources = (src, *(src.with_name(f"ft_tc_{name}.py") for name in
                      ("quartic_mechanism", "isotherm", "width", "width_decimal")))
    return dict(seed=None, source_sha256={p.name: sha256(p) for p in sources},
                inputs={p.relative_to(ROOT).as_posix(): sha256(p) for p in (prior, LOCAL)},
                rows=rows, intervals=bands, comparisons=comparisons, peak=peak, compatibility=tests)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    out = parser.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    report = evaluate()
    with out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, allow_nan=False, indent=2)
        f.write("\n")
    print(report["comparisons"], report["compatibility"])
