"""Independent seam checks, negative-beta majorant and longitudinal secants."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_hot import panels, sources, digest
from ft_tc_crossing_strip_join import run as join, extrema, CODE
from ft_tc_crossing_strip_local import BASE, DOMAIN
from ft_tc_enclosure import I, ONE, S, fmt, scaled
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, box, provenance
from ft_tc_strong_window_bounds import angular, ellipse
from ft_tc_upper_join import verified

MODULES = (*CODE,"crossing_strip_audit","crossing_strip_hot","strong_window_bounds")


def negative_edge(spec,proof):
    """Certify the old max-over-beta constants when d=.4005 (bond up to .60025)."""
    real,imag,mod = ellipse(spec)
    d = point(spec.label)
    k = point("3") if spec.mode=="hot" else mod
    wall = point(".4")+d/2
    excess = I(max(0,wall.hi-scaled(".6")))
    demand(d.hi<=wall.lo and spec.mode in ("hot","warm"),"bond comparison")
    n,z = scaled(proof["norm"]),scaled(proof["z"])
    records = []
    grid = [real.lo+i*(real.hi-real.lo)//64 for i in range(65)]
    for l,r in zip(grid,grid[1:]):
        if l>=0 or not excess.hi:
            continue
        norm,_,v = angular(I(l,r),d,imag,k)
        # The norm needs one extra bond factor. Only the second candidate
        # for z uses the norm squared, so inflating the minimum by f^2 works.
        f = (excess*I(-l)).exp()
        a,b = (norm*f).hi,(v*f*f).hi
        demand(a<n and b<z,"insufficient aggregate ellipse bounds")
        records.append(dict(real=I(l,r).pair(),factor=fmt(f.hi),norm=fmt(a),z=fmt(b)))
    return dict(delta=spec.label,bond=fmt(wall.hi),norm=fmt(n),z=fmt(z),slices=records)


def run(folder):
    files = [folder/(name+".json") for name in ("join","hotaudit","hot/status")]
    files.extend([folder/"hot"/"grid.jsonl.gz",BASE/"peaks9.json"])
    src = provenance(MODULES,files)
    total,hot,status = map(verified,files[:3])
    replay = join(folder)
    demand(all(v==total[k] for k,v in replay.items() if k not in ("base","python")),
           "join replay")
    demand(status["hashes"]==sources() and status["sha256"]==digest(files[3]),
           "input integrity")
    old = [b for record in hot["records"] for b in record["proof"]["beta_major"]]
    edges = [negative_edge(s,b) for s,b in zip(panels(),old,strict=True)]
    active = [e for e in edges if e["slices"]]
    demand(len(active)==1 and active[0]["delta"]=="0.4005","hot edge")
    first,last = map(extrema,verified(files[4])["cases"])
    width = I(DOMAIN.hi-DOMAIN.lo)
    slopes = {}
    for key,bounds in total["d_dDelta"].items():
        mean = (box(last[key])-box(first[key]))/width
        envelope = box(bounds)
        demand(envelope.lo<=mean.lo<=mean.hi<=envelope.hi,"secant "+key)
        slopes[key] = mean.pair()
    demand(src["hashes"]==provenance(MODULES,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=DOMAIN.pair(),negative_beta=active[0],
                secants=slopes,scope="Final join plus the negative-real-beta norm correction "
                                      "and all endpoint secants.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
