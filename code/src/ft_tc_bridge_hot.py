"""Full-field hot strip for the fixed-coupling FT-TC path.

For 0<g<=G and every T,Delta here F=a4>0. If a=-a2 <= 1/(16g^2), the shifted Schur
test up to x=h^2=1.45, followed by the *fixed-g* tail, excludes all h>0.
No assertion about g_local at larger fields is needed.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Rat
import hashlib
import json
from pathlib import Path
import platform
import subprocess

from ft_tc_enclosure import I, S, scaled, fmt
from ft_tc_global import P, ingredients, schur
from ft_tc_global_report import ROOT, sha, write
from ft_tc_open_trace import demand, XMAX
from ft_tc_rectangle_nodes import roots
from ft_tc_upper_bounds import enclose, spectral_bounds, circle, show, square, tail
from ft_tc_upper_interp import build, Tensor


T0, T1, D0, D1 = ".36", ".601", ".40024", ".40026"
G, Q, C = ".54777", "1", ".3"
NB, ND, DEGREE = 64, 4, 28
END, RADIUS = "1.45", "1.5"
RB, RD = Rat("3.2"), Rat(32768)
MF, MFIELD = 10**5, 10**11
F_ERR, FIELD_ERR = "1e-12", "1e-6"
LABELS = ("W", "shift", "trace", "det")
MODULES = ("bridge_hot", "enclosure", "global", "global_report", "open_trace",
           "rectangle", "rectangle_nodes", "sextic_box", "upper_bounds",
           "upper_interp", "upper_nodes", "upper_core")


def bounds():
    """Cover det(G)/x^2 directly, so the sign of the sextic is immaterial."""
    beta, delta = (1/Rat(T1), 1/Rat(T0)), (Rat(D0), Rat(D1))
    x, R = map(enclose, (END, RADIUS))
    # circle() uses q=1.35,c=.65. Its norm majorants are increasing in
    # these nonnegative parameters. For F we must divide by our own 4q^2.
    demand(0 < Rat(Q) <= Rat("1.35") and 0 <= Rat(C) <= Rat(".65"), "Schur constants")
    demand(0 < x.lo and x.hi < R.lo and x.hi <= XMAX*S, "field range")
    result = {}
    for axis, r in (("beta", RB), ("delta", RD)):
        u = spectral_bounds(beta, delta, r, axis, False)
        small = circle(u, enclose(".04"))
        small["F"] = square(small["G"])/(square(2*enclose(Q)*small["R"])
                                         *u["gap_min"]*u["beta_min"])
        big = circle(u, R)
        big["det_over_x2"] = square(big["G"])/(R*(R-x))
        demand(small["F"].hi < MF*S, "quartic majorant")
        demand(max(big[k].hi for k in ("W", "shift", "trace", "det_over_x2")) < MFIELD*S,
               "Schur majorant")
        result[axis] = dict(radius=str(r), domain=show(u), small=show(small), large=show(big))
    errors = {}
    for key, majorant, budget in (("F", MF, F_ERR), ("fields", MFIELD, FIELD_ERR)):
        error = tail(ND, RD, majorant)+2*ND*tail(NB, RB, majorant)
        demand(error < Rat(budget), key+" budget")
        errors[key] = dict(majorant=majorant, upper=fmt(enclose(error).hi), budget=budget)
    c0 = 1/(16*square(enclose(G)))
    cutoff = 16*square(c0)*x
    demand(cutoff.lo > S, "fixed coupling cutoff")
    return dict(axes=result, errors=errors, c0_at_g_max=c0.pair(), tail_ratio_min=fmt(cutoff.lo))


def node(index):
    i, j = divmod(index, ND)
    b0, b1 = I(scaled(T1)).inv(), I(scaled(T0)).inv()
    d0, d1 = I(scaled(D0)), I(scaled(D1))
    t = 2/(b0+b1+(b1-b0)*roots(NB)[i])
    d = (d0+d1+(d1-d0)*roots(ND)[j])/2
    z = ingredients(t, d, DEGREE)
    p = schur(z, I(scaled(Q)), I(scaled(C)), "outside")
    return [z["local"]["a4"]]+[v for k in LABELS for v in p[k].t[2 if k=="det" else 0:]]


def cover_fields(polys, lo=0, hi=scaled(END), depth=0):
    x = I(lo, hi)
    margins = {k: polys[k].interval(x).lo-scaled(FIELD_ERR) for k in LABELS}
    if min(margins.values()) > 0:
        return [dict(x=x.pair(), **{k: fmt(v) for k,v in margins.items()})]
    if depth == 8:
        return None
    mid = (lo+hi)//2
    left = cover_fields(polys, lo, mid, depth+1)
    right = cover_fields(polys, mid, hi, depth+1) if left else None
    return left+right if left and right else None


def cover_beta(tensors, lo=-S, hi=S, depth=0):
    s, t = I(lo,hi), I(-S,S)
    lower = tensors["a4"].at(s,t)[0].lo-scaled(F_ERR)
    if lower > 0:
        fields = cover_fields({k: P(tensors[k].at(s,t)) for k in LABELS})
        if fields:
            return [dict(s=s.pair(), F=fmt(lower), fields=fields)]
    demand(depth < 14, "undecided hot region "+str(s.pair()))
    mid = (lo+hi)//2
    return cover_beta(tensors, lo, mid, depth+1)+cover_beta(tensors, mid, hi, depth+1)


def audit(cells):
    """Require exact adjacent endpoints and a positive lower bound in every cell."""
    s = -S
    for row in cells:
        a,b = map(scaled, row["s"])
        demand(s == a < b <= S and scaled(row["F"]) > 0, "beta coverage or F")
        s = b
        x = 0
        for tile in row["fields"]:
            l,r = map(scaled, tile["x"])
            demand(x == l < r <= scaled(END), "field coverage")
            demand(all(scaled(tile[k])>0 for k in LABELS), "Schur lower bound")
            x = r
        demand(x == scaled(END), "missing tail")
    demand(s == S, "missing beta endpoint")


def sources():
    files = [Path(__file__).resolve().with_name("ft_tc_"+name+".py") for name in MODULES]
    return {f.relative_to(ROOT).as_posix(): sha(f) for f in files}


def run(workers):
    src = sources()
    analytic = bounds()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(node, range(NB*ND)))
    layout = {"a4": 1, **{k: DEGREE+1-2*(k=="det") for k in LABELS}}
    demand(all(len(row)==sum(layout.values()) for row in rows), "series degree")
    digest = hashlib.sha256()
    for row in rows:
        digest.update((json.dumps([(v.lo,v.hi) for v in row],separators=(",",":"))+"\n").encode())
    tensors = {k: Tensor(mat) for k,mat in build(rows, NB, ND, layout).items()}
    cells = cover_beta(tensors)
    audit(cells)
    demand(sources()==src, "source drift")
    minima = {k: fmt(min(scaled(tile[k]) for row in cells for tile in row["fields"]))
              for k in LABELS}
    minima["F"] = fmt(min(scaled(row["F"]) for row in cells))
    return dict(seed=None, base=subprocess.check_output(["git","rev-parse","HEAD"], cwd=ROOT,
                                                        text=True).strip(),
                hashes=src, python=platform.python_version(), workers=workers, J="-0.2", omega="1",
                scope="F positive; all h>0 excluded if 0<g<=g_max and -a2<=1/(16g^2)",
                g_max=G, q=Q, c=C, bounds=[T0,T1,D0,D1], grid=[NB,ND], degree=DEGREE,
                nodes_sha256=digest.hexdigest(), x_end=END, det="det(G_theta)/x^2",
                analytic=analytic, minima=minima, cells=cells)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", required=True, type=Path)
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data = run(args.workers)
    write(args.output, data)
    print("beta intervals", len(data["cells"]), "field tiles",
          sum(len(row["fields"]) for row in data["cells"]), data["minima"])
