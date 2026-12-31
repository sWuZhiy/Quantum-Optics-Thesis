"""Sharper complex-field disk via exact (two-site, doubled bond) norm traces."""
import argparse
from math import factorial
from pathlib import Path
import json
import subprocess

from ft_tc_enclosure import I, ONE, S, ZERO, fmt, scaled
from ft_tc_jump_bound import need, ROOT
from ft_tc_sextic_box import sextic_box
from ft_tc_width import read, sha256

J = I(-S//5)


def multiply(a, b):
    return [[sum((x*y for x,y in zip(row,col)),ZERO) for col in zip(*b)] for row in a]


def trace(beta, delta, left, right):
    """Enclose Tr exp(-beta H_2) by a matrix series in the max row-sum norm."""
    diag = [2*J-delta, -2*J, -2*J, 2*J+delta]
    eye = [[ONE if i==k else ZERO for k in range(4)] for i in range(4)]
    mat = [[-beta*[diag[i],right/2,left/2,ZERO][i^k]/64
            for k in range(4)] for i in range(4)]
    need(max(sum(x.mag() for x in row) for row in mat) <= S//2, "matrix reduction failed")
    need(2*S < (1 << 45)*factorial(45), "insufficient matrix series order")
    y = eye
    for n in range(44,0,-1):
        z = multiply(mat,y)
        y = [[eye[i][k]+z[i][k]/n for k in range(4)] for i in range(4)]
    y = [[v+I(-1,1) for v in row] for row in y]
    for _ in range(6):
        y = multiply(y,y)
    return sum(y[i][i] for i in range(4))


def trace_disk(t,d):
    beta = t.inv()
    u, v = ((-beta*(J+s*d/2)).exp() for s in (-1,1))
    w = (beta*J).exp()
    disc = ((u-v)*(u-v)+4*w*w).sqrt()
    lam = (u+v+disc)/2
    circle = I((disc/(2*lam)).lo)
    need(0 < 2*circle.lo < S, "spectral separation")
    a = trace(beta,d,ZERO,ZERO)
    norm = lam*lam

    def test(r):
        b = trace(beta,d,r,ZERO)
        c = trace(beta,d,r,r)
        b2 = (b-a)/norm
        d2 = (c-2*b+a)/norm
        need(b2.lo > 0 and d2.lo > 0, "unresolved norm difference")
        return circle*(1-circle-d2.sqrt())-b2, b2, d2

    low,high = 0,4*t.lo
    # Only the final passing radius is used. The positive path sums
    # increase with |h|, so the boundary test also covers the interior.
    for _ in range(19):
        mid = (low+high)//2
        if test(I(mid))[0].lo > 0:
            low = mid
        else:
            high = mid
    r = I(low)
    margin, b2, d2 = test(r)
    need(low>0 and margin.lo>0,"disk not certified")
    return r,circle,margin,b2,d2


def exclusion(row):
    t,d = (I(*map(scaled,row[k])) for k in ("T","delta"))
    r, circle, margin, b2, d2 = trace_disk(t,d)
    coef = sextic_box(t,d)
    a,p,v = -coef["a2"],coef["a4"],coef["a6"]
    if row["at_root_only"]:
        need(p.sign()==0, "root not enclosed")
        p = ZERO
    need(a.lo>0 and p.lo>=0 and v.lo>0, "incorrect signs")
    # Work directly with lambda(h)/lambda(0) - 1. Odd terms vanish.
    # Its h^2, h^4, h^6 coefficients are known. Bessel's inequality for
    # the remaining coefficients improves over termwise Cauchy bounds.
    rr = r*r
    z = a/t
    m2 = z*rr
    m4 = (z*z/2-p/t)*rr*rr
    m6 = (z*z*z/6-z*p/t-v/t)*rr*rr*rr
    tail = (circle*circle-m2*m2-m4*m4-m6*m6).sqrt()
    scale = t*tail/(rr*rr*rr*rr)

    def residual(h):
        x = h*h
        # Lower bound on T [exp(a*x/T) - lambda(h)/lambda0]/x^2.
        # Keep terms through x^3 in exp, whose remaining terms are positive.
        return p+(v+z*p)*x-scale*x*x/(1-(x/rr)*(x/rr)).sqrt()

    lo, hi = 0, r.lo
    for _ in range(55):
        m = (lo+hi)//2
        if residual(I(m)).lo > 0:
            lo = m
        else:
            hi = m
    h = I(lo//scaled("1e-9")*scaled("1e-9"))
    need(h.lo>0 and residual(h).lo>0, "insufficient small-field bound")
    return dict(T=row["T"],delta=row["delta"],at_root_only=row["at_root_only"],
                previous_h=row["h"], h=fmt(h.lo), radius=fmt(r.lo), circle=fmt(circle.lo),
                coupling_squared=b2.pair(), nonconstant_squared=d2.pair(),
                margin=fmt(margin.lo), coefficient_norm_upper=fmt(tail.hi),
                residual_lower=fmt(residual(h).lo))


def evaluate(folder):
    old, scans = folder/"exclusion.json",folder.parent/"2027-01-01-ft-tc-bend"/"scans.json"
    prior = read(old)
    src = Path(__file__).resolve()
    sources = [src]+[src.with_name("ft_tc_"+s+".py") for s in ("enclosure","sextic_box","small_field")]
    choices = prior["continuous_samples"]+prior["low"]
    checks = [exclusion(row) for row in choices]
    folds = {k:exclusion(v) for k,v in prior["folds"].items()}
    for row in read(scans)["rows"]:
        if "recheck" not in row:
            continue
        actual, = [z for z in checks if (float(z["T"][0]),float(z["delta"][0]))==(row["T"],row["delta"])]
        path = ROOT/row["recheck"]["file"]
        need(sha256(path)==row["recheck"]["sha256"],"data drift")
        hs = [scaled(v["h"]) for v in read(path)["case"]["results"]]
        actual.update(covered=sum(0<h<=scaled(actual["h"]) for h in hs),
                      total=len(hs),largest=fmt(max(hs)))
    return dict(J="-0.2",omega="1",seed=None,
                base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                hashes={p.relative_to(ROOT).as_posix():sha256(p) for p in [old,scans,*sources]},
                checks=checks,folds=folds)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",required=True,type=Path)
    out = ap.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    report = evaluate(ROOT/"results/runs/2027-01-01-ft-tc-enclosure")
    with out.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(report,stream,allow_nan=False,indent=2)
        stream.write("\n")
    for row in report["checks"]:
        print(row["T"][0],row["delta"][0],row["h"],row.get("covered"),row.get("total"))
    print({k:v["h"] for k,v in report["folds"].items()})
