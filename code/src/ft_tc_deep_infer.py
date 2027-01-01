"""Transfer a two-sided photon measurement to an indirect latent heat.

Requires independent coexistence-line measurements with bounded errors.
"""
import argparse
from pathlib import Path
from ft_tc_deep_series import CODE, Long
from ft_tc_enclosure import I, S, fmt
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_low_signal import derivatives, gaps, readout, slope
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, pm, power, provenance
from ft_tc_upper_join import verified

STEPS = tuple(point(q) for q in (".0003",".0004",".0005",".0006",".0008",".001",
                                 ".0012",".0014",".0016",".0018",".002"))
EG = point("1e-8")
ET = point("1e-6")


def stencil(c,z,step):
    g,t,p,q = [box(z[k]) for k in ("g","T","P","Q")]
    arc = c.arc(t)
    k = slope(arc)
    demand(k.hi<0 and not (q+2*t*p*k/g).sign(),"Clapeyron identity")
    span = t+pm(step+2*ET)
    d = derivatives(c,span)
    trunc = I(d["gttt"].mag())*step*step/6
    return dict(T=t,g=g,P=p,Q=q,gt=k,span=span,half_step=step,truncation=trunc,**d)


def run(folder):
    paths = [folder/v for v in ("series9.json","sides.json")]
    data,sides = map(verified,paths)
    demand(data["passed"] and sides["passed"] and len(data["rows"])==2,"inputs")
    cases = []
    for row,z in zip(data["rows"],data["cases"],strict=True):
        chart = Long(row)
        base = [w for w in sides["cases"] if w["delta"]==chart.label]
        demand([w["tag"] for w in base]==["P","Q"],"independent preparations")
        grid = []
        for step in STEPS:
            stations = [stencil(chart,z[k],step) for k in ("P","Q")]
            evals = {}
            for t in (".02",".05"):
                comp = [readout(s,ep=point(t),eg=EG,et=ET) for s in stations]
                margins = gaps(*comp)
                evals[t] = dict(N=max(w["targets"][t]["N"] for w in base),
                                stations=list(map(pair,comp)),margins=pair(margins),
                                ordered=all(w.lo>0 for w in margins.values()))
            grid.append(dict(half_step=fmt(step.lo),settings=list(map(pair,stations)),options=evals))
        best = min(range(len(grid)),key=lambda j:max(
            box(q["slope_relative_error"]).hi for q in grid[j]["options"][".05"]["stations"]))
        w = grid[best]
        demand(all(a["ordered"] for a in w["options"].values()),"indirect ranking")
        print(chart.label,w["half_step"],[float(q["slope_relative_error"][1])
                                          for q in w["options"][".05"]["stations"]])
        cases.append(dict(delta=chart.label,best_index=best,grid=grid))
    return dict(**provenance((*CODE,"low_signal","deep_infer"),paths),
                passed=True,cases=cases,EG=fmt(EG.hi),ET=fmt(ET.hi),
                scope="Requires externally located phase boundaries. Not calorimetry.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
