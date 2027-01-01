"""Compose the readout certificates. No thermal or static samples are fabricated."""
import argparse
from fractions import Fraction
from math import isfinite
from pathlib import Path

import ft_tc_deep_adapt as stencil
from ft_tc_deep_center import Design, requests
from ft_tc_deep_sides import measured, HITS, GAIN
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, fmt, provenance
from ft_tc_upper_join import verified

MODULES = (*stencil.SOURCES,"deep_center","deep_sides","deep_protocol")


def estimate(design,n,measure):
    """Callback(phase, temperature, coupling) -> signed scaled quadrature.

    The design contains NO coexistence g, latent heat or photon jump.
    Temperature and coupling are passed to the callback as Fractions.
    Each call must supply a fresh, independently equilibrated reading.
    """
    plan = Design(**design["plan"])
    if type(n) is not int or n<plan.N:
        raise ValueError("system size below this design's sufficient threshold")
    t = Fraction(design["temperature"])
    l,r = requests(lambda g:measure("center",t,g),plan,design["offset"])
    center = (l+r)/2
    p = measured(*[[measure("side",t,g) for _ in range(HITS)] for g in (l,r)])
    if p<=0 or not isfinite(p):
        raise ArithmeticError("photon jump unresolved")
    result = dict(P=p,estimated_g=float(center),g_pair=list(map(float,(l,r))))
    if "slope_step" in design:
        dt = Fraction(design["slope_step"])
        estimates = [sum(stencil.locate(lambda g:measure("slope",t+j*dt,g)))/2
                     for j in (-1,1)]
        if estimates[0]<=estimates[1]:
            raise ArithmeticError("latent heat unresolved")
        result.update(Q_indirect=float(t*(estimates[0]-estimates[1])/(dt*center))*p,
                      g_stencil=list(map(float,estimates)))
    return result


def run(folder):
    paths = [folder/(k+".json") for k in ("center","sides","adapt","infer")]
    centers,sides,endpoints,slopes = map(verified,paths)
    demand(all(d["passed"] for d in (centers,sides,endpoints,slopes)),"upstream")
    err = point(centers["with_sides_failure"])+len(centers["groups"])*point(endpoints["stencil_failure"])
    demand(err.hi<point("1e-6").lo,"family budget")
    groups = {}
    total = 0
    for key,group in centers["groups"].items():
        rows = []
        for z in group["rows"]:
            row = {k:z[k] for k in ("delta","tag","plan","temperature","offset")}
            plan = Design(**row["plan"])
            case, = [s for s in sides["cases"] if (s["delta"],s["tag"])==(z["delta"],z["tag"])]
            w = case["targets"][key]
            demand(plan.N>=w["N"] and point(plan.T_error).hi<=box(w["settings"]["T_half_width"]).lo
                   and plan.steps>0 and box(z["spare"]).lo>0,"side boxes")
            shots = plan.steps+2*HITS
            if z["tag"] in ("P","Q"):
                ref, = [s for s in slopes["cases"] if s["delta"]==z["delta"]]
                best = ref["grid"][ref["best_index"]]
                row["slope_step"] = best["half_step"]
                t = point(row["temperature"])
                demand(best["options"][key]["ordered"] and plan.N>=endpoints["min_N"]
                       and box(z["g_radius"]).hi<point(slopes["EG"]).lo
                       and box(z["T_drift"]).hi<point(slopes["ET"]).lo,"stencil conditions")
                for j in (-1,1):
                    s, = [s for s in endpoints["rows"] if
                          (s["delta"],s["station"],s["sign"])==(z["delta"],z["tag"],j)]
                    demand(box(s["T"]).pair()==(t+j*point(row["slope_step"])).pair(),"same T")
                shots += 2*endpoints["steps"]
            row["independent_preparations"] = shots
            total += shots
            rows.append(row)
        groups[key] = rows
    demand(sum(len(v) for v in groups.values())==12 and total==3011,"scope")
    return dict(**provenance(MODULES,paths),passed=True,groups=groups,
                side_shots=HITS,side_gain=fmt(GAIN.hi),center_gain=centers["gain"],
                slope_controls={k:endpoints[k] for k in ("T_error","g_error","gain","steps")},
                all_preparations=total,any_failure=fmt(err.hi),
                scope="Per-design runs. Separate slope measurements for each tolerance.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.input.resolve())
    print(result["all_preparations"],result["any_failure"])
    write(args.output,result)
