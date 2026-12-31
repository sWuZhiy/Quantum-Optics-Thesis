"""Improve weak first-order witnesses by bounding the eigenvalue before taking log."""
import argparse
from pathlib import Path
import json
import subprocess

from ft_tc_enclosure import I, scaled, fmt
from ft_tc_pair_trace import ROOT, trace_disk, read, sha256, need
from ft_tc_sextic_box import sextic_box


def improve(row):
    t,d = [I(scaled(row[k])) for k in ("T","delta")]
    r, circle, margin, b2, d2 = trace_disk(t,d)
    coef = sextic_box(t,d)
    a,b,v = -coef["a2"],-coef["a4"],coef["a6"]
    need(min(a.lo,b.lo,v.lo)>0, "wrong signs")
    rr, z = r*r, a/t
    m2 = z*rr
    m4 = (z*z/2+b/t)*rr*rr
    m6 = (z*z*z/6+z*b/t-v/t)*rr*rr*rr
    tail = (circle*circle-m2*m2-m4*m4-m6*m6).sqrt()
    scale = t*tail/(rr*rr*rr*rr)
    slope = z*b-v
    need(slope.hi < 0, "upper envelope requires negative slope")

    def remainder(x):
        return scale*x*x/(1-(x/rr)*(x/rr)).sqrt()

    def lower(x):
        # T*(lambda/lambda0 - exp(z*x))/x^2 >= delta.
        ex = (z*x).exp()
        delta = b+slope*x-remainder(x)-t*z*z*z*z*ex*x*x/24
        if delta.lo <= 0:
            return 0
        # log(1+u) >= u/(1+u). Only evaluate after checking u>0.
        return (x*delta/(ex+x*x*delta/t)).lo

    def upper(y):
        # Upper envelope for R(sqrt(x))-a over 0 <= x <= y.
        quad = b+slope*y if (b+2*slope*y).lo>=0 else b
        return y*(quad+remainder(y))

    # Trial selector. Proof uses the final point and cutoff alone.
    left, right = 0,rr.lo//2
    for _ in range(100):
        h1,h2 = I((2*left+right)//3),I((left+2*right)//3)
        if lower(h1) < lower(h2):
            left = h1.lo
        else:
            right = h2.lo
    x = I((left+right)//2)
    gain = I(lower(x))
    need(gain.lo>0 and 0<x.lo<rr.lo, "no finite gain")
    left, right = 0,x.lo
    for _ in range(80):
        m = I((left+right)//2)
        if upper(m).hi<gain.lo:
            left = m.lo
        else:
            right = m.lo
    y = I(left)
    need(0<y.lo<x.lo and upper(y).hi<gain.lo, "no exclusion")
    jump = (y*(a+gain)).sqrt()
    depth = gain/(4*a.sqrt()*(a+gain).sqrt()*(a.sqrt()+(a+gain).sqrt()))
    return dict(T=row["T"],delta=row["delta"],radius=fmt(r.lo),circle=fmt(circle.lo),
                margin=fmt(margin.lo),coupling_squared=b2.pair(),nonconstant_squared=d2.pair(),
                coefficient_norm_upper=fmt(tail.hi),trial_squared=fmt(x.lo),excluded_squared=fmt(y.lo),
                gain_lower=fmt(gain.lo),excluded_gain_upper=fmt(upper(y).hi),
                jump_lower=fmt(jump.lo),depth_lower=fmt(depth.lo),
                local_energy_drop_lower=fmt((x*gain).lo),
                previous_jump=row["jump_lower"],previous_depth=row["depth_lower"])


def evaluate():
    old = ROOT/"results/runs/2027-01-01-ft-tc-enclosure/bounds.json"
    src = Path(__file__).resolve()
    files = [src,old]+[src.with_name("ft_tc_"+s+".py") for s in ("enclosure","sextic_box","pair_trace")]
    return dict(J="-0.2",omega="1",seed=None,
                base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                hashes={p.relative_to(ROOT).as_posix():sha256(p) for p in files},
                rows=[improve(r) for r in read(old)["rows"]])


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",required=True,type=Path)
    out=ap.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    report=evaluate()
    with out.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(report,stream,allow_nan=False,indent=2)
        stream.write("\n")
    for row in report["rows"]:
        print(row["T"],row["delta"],*[f"{float(row[k]):.7g}" for k in
              ("jump_lower","depth_lower","local_energy_drop_lower")])
