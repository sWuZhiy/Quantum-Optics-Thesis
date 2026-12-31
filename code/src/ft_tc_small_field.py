"""Exclude a competing small-field maximum at positive and zero quartic.

The exclusion is uniform on the real field interval including all points
between the grid nodes. No conclusion beyond that interval is implied.
"""
import argparse
from pathlib import Path
import json
import subprocess

from ft_tc_bend import BEND, CERT, SERIES
from ft_tc_enclosure import I, scaled, fmt
from ft_tc_jump_bound import ROOT, disk, need
from ft_tc_sextic_box import sextic_box
from ft_tc_width import read, sha256


def exclusion(tbox, dbox, at_root=False):
    t, d = (I(*map(scaled, b)) for b in (tbox, dbox))
    coef = sextic_box(t, d)
    _, r, circle, margin, bound = disk(t, d, "block")
    p, v = coef["a4"], coef["a6"]
    if at_root:
        # Applies to the enclosed root ONLY, not the whole parameter box.
        need(p.sign() == 0, "no possible root")
        p = I(0)
    need(p.lo >= 0 and v.lo > 0, "wrong sign for exclusion")
    rr = r*r
    c = bound/((rr*rr)*(rr*rr))

    def residual(h):
        x = h*h
        return p+v*x-c*x*x/(1-x/rr)

    # Concavity gives positivity in the open interval from the endpoint test.
    low, high = 0, r.lo
    for _ in range(72):
        mid = (low+high)//2
        if residual(I(mid)).lo > 0:
            low = mid
        else:
            high = mid
    # Truncate h outward from the remaining unverified region.
    h = I(low//scaled("1e-10")*scaled("1e-10"))
    need(0 < h.lo < r.lo and residual(h).lo > 0, "cutoff failed")
    return dict(T=tbox, delta=dbox, at_root_only=at_root, radius=fmt(r.lo),
                spectral_circle=fmt(circle.lo), isolation_margin=fmt(margin.lo),
                free_energy_bound=fmt(bound.hi), h=fmt(h.lo), positive_lower_at_h=fmt(residual(h).lo),
                a4=p.pair(), a6=v.pair())


def evaluate():
    prior, new = SERIES/"summary.json", BEND/"scans.json"
    cert = read(CERT)
    samples = []
    for row in read(prior)["rows"]+read(new)["rows"]:
        if row["order"] != "continuous":
            continue
        result = exclusion([str(row["T"])]*2, [str(row["delta"])]*2)
        if "recheck" in row:
            path = ROOT/row["recheck"]["file"]
            need(sha256(path) == row["recheck"]["sha256"], "precision input drift")
            probe = read(path)["case"]["results"]
            result.update(decimal_total=len(probe),
                          decimal_covered=sum(scaled(r["h"])<=scaled(result["h"]) for r in probe))
        samples.append(result)
    roots = []
    for key in ("lines", "verticals", "low", "pocket"):
        for line in cert[key]:
            for root in line["roots"]:
                if line["variable"] == "T":
                    roots.append(exclusion(root["bracket"],[line["delta"]]*2,True))
                else:
                    roots.append(exclusion([line["T"]]*2,root["bracket"],True))
    folds = {k:exclusion(v["T"],v["delta"],True) for k,v in cert["folds"].items()}
    low = [exclusion([".12559936"]*2,[d]*2) for d in (".400258515",".40026")]
    src = Path(__file__).resolve()
    sources = [src]+[src.with_name("ft_tc_"+s+".py") for s in ("jump_bound","enclosure","sextic_box")]
    return dict(seed=None, J="-0.2", omega="1",
                base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                hashes={p.relative_to(ROOT).as_posix():sha256(p) for p in [prior,new,CERT,*sources]},
                continuous_samples=samples, roots=roots, folds=folds, low=low)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",required=True,type=Path)
    out = ap.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    report = evaluate()
    with out.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(report,stream,allow_nan=False,indent=2)
        stream.write("\n")
    for row in report["continuous_samples"]:
        print(row["T"][0],row["delta"][0],row["h"],row.get("decimal_covered"),row.get("decimal_total"))
    print("root minimum",min(float(r["h"]) for r in report["roots"]))
    print("folds",{k:v["h"] for k,v in report["folds"].items()})
