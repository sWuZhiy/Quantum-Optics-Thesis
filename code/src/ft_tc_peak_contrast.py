"""Robust loss of contrast and of static barrier near the merger.

Use second derivatives between the peaks instead of subtracting two
nearly equal numbers. All conditional intervals stay on the physical arc.
"""
import argparse
from pathlib import Path

from ft_tc_enclosure import I
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_peak_audit import pair, MODULES
from ft_tc_peak_band import Surface, arc, box, point, root, power
from ft_tc_peak_chart import OLD
from ft_tc_scale_field import provenance
from ft_tc_scale_series import mid
from ft_tc_upper_join import verified


def coefficients(fold,report):
    lim = fold["limits"]
    b,t,k,v = (box(lim[z]) for z in ("half_F_TT","t","F_delta","v"))
    a = box(report["offsets"]["log_slope"])
    loss = k*a*a/(4*b)
    height = power(k,3)/(54*v*v)
    return dict(contrast=loss,barrier=height,N=t/height)


def section(surf,tc,z,coeff):
    e = box(z["epsilon"])
    d = point(z["delta"])
    span = mid(tc)+65*I(-e.hi,e.hi)
    demand(surf.section(span,d).jets[1][0,0].hi < 0,"outside coexistence")
    peaks = {}
    for k in ("P","Q"):
        grad = lambda t:arc(surf,t,d)[k+"t"]
        demand(grad(I(span.lo)).lo>0 and grad(I(span.hi)).hi<0,"peak bracket")
        tt = root(span,grad,lambda t:arc(surf,t,d)[k+"tt"])
        peaks[k] = arc(surf,tt,d)
    p,q = peaks["P"],peaks["Q"]
    gap = q["T"]-p["T"]
    demand(gap.lo>0,"overlap")
    both = I(p["T"].lo,q["T"].hi)
    v = arc(surf,both,d)
    out = dict(T_P=p["T"],T_Q=q["T"],gap=gap)
    for name,peak in peaks.items():
        demand(peak[name].lo>0 and v[name+"tt"].hi<0, "curvature")
        # Exact Taylor mean-value remainder about each true maximum.
        loss = -v[name+"tt"]*gap*gap/(2*peak[name])
        sec = surf.section(peak["T"],d)
        x = peak["x"]
        height = -2*sec.partial(I(0,x.hi),2)*power(x,3)/27
        demand(height.lo>0, "barrier")
        out[name+"_loss"] = loss
        out[name+"_barrier"] = height
        out[name+"_loss_ratio"] = loss/(coeff["contrast"]*e)
        out[name+"_barrier_ratio"] = height/(coeff["barrier"]*power(e,3))
    return dict(delta=z["delta"],epsilon=z["epsilon"],**pair(out))


def run(folder):
    paths = [folder/"chart.json",folder/"audit.json",OLD/"fold.json",OLD/"report.json"]
    surf = Surface(paths[0])
    audit,fold,report = map(verified,paths[1:])
    demand(audit["passed"] and fold["passed"] and report["passed"],"status")
    limits = coefficients(fold,report)
    tc = box(fold["limits"]["t"])
    rows = [section(surf,tc,z,limits) for z in fold["sections"]]
    return dict(**provenance((*MODULES,"peak_contrast"),paths),passed=True,
                limits=pair(limits),rows=rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.input.resolve())
    print(result["limits"])
    for r in result["rows"]:
        print(float(r["epsilon"][0]),*[list(map(float,r[k])) for k in r if k.endswith("_ratio")])
    write(args.output,result)
