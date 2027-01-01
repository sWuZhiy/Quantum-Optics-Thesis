"""Robustness to common coupling offsets and independent temperature errors."""
from pathlib import Path
from itertools import product
import argparse
import numpy as np
from ft_tc_scaleup_mix import CODE, Mixture, curve, Table, Wider
from ft_tc_scaleup_corrected import Broad
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified
from ft_tc_open_trace import demand
from ft_tc_global_report import write


def stress(m, tau, eps, size):
    scale = tau*m.s["g"]*m.s["Q"]/(2*m.t*m.s["P"])
    points = []
    for frac in (0., .05, .1, .2, .3, .4):
        shifts = (-frac, 0., frac) if frac else (0.,)
        pairs = []
        for g in shifts:
            low = [m.prepare((-1+j)*tau, g*scale) for j in shifts]
            high = [m.prepare((1+j)*tau, g*scale) for j in shifts]
            pairs.extend(product(low,high))
        def cost(n):
            values = [m.ratios(m.average(b,n)-m.average(a,n)) for a,b in pairs]
            return np.max(np.abs(np.array(values)-1),axis=0).tolist()
        errors = [cost(size*u) for u in (1.00001,1.5,2,4,10)]
        points.append(dict(fraction=frac, errors=errors, passed=[max(y)<=eps for y in errors]))
    demand(points[0]["passed"][0],"reference design")
    return dict(tau=tau, scale=scale, tested=points)


def run(folder):
    files = [folder/k for k in ("thermal/pair.json","thermal/rings.json","thermal/wide.json",
                               "dyn/dynamic.json","dyn/extension.json","dyn/next.json","thermal/finite.json")]
    ref,r,w,d,e,a,b = map(verified,files)
    cases = {}
    for k,v in ref["cases"].items():
        row = {}
        for tag,line in v["stations"].items():
            if k in r["cases"]:
                m = Mixture(r["settings"][k][tag],curve(r["cases"][k][-1],tag)[0],
                            d["cases"][k][tag])
            elif k in w["cases"]:
                m = Wider(Table(w["cases"][k][-1],tag),e["cases"][k][tag])
            else:
                m = Wider(Table(line["thermal"][-1],tag),line["mode"])
            row[tag] = stress(m,line["plan"]["tau"],v["eps"],v["common"])
        cases[k] = row
        print(k, [max(z["fraction"] for z in row[tag]["tested"] if all(z["passed"][2:]))
                  for tag in ("P","Q")], [row[tag]["scale"] for tag in ("P","Q")])
    z = Broad(Table(w["cases"]["0.3"][-1],"joint"),e["cases"]["0.3"]["joint"])
    z.attach(a["cases"]["0.3"]["joint"])
    delta_g = float(b["nominal_g"])-z.s["g"]
    control = []
    for window in b["cases"]:
        tau = float(window["tau"])
        raw = z.threshold(tau)
        aligned = z.threshold(tau,delta_g)
        demand(raw["stable_scan"] and aligned["stable_scan"],"size stability")
        control.append(dict(tau=tau, nominal=aligned, recentered=raw, bound=window["means"]["N"]))
        print(tau,aligned["N"],raw["N"])
    return dict(**provenance((*CODE,"scaleup_corrected","scaleup_calibration"),files),
                passed=True,cases=cases,control=control,delta_g=delta_g,
                multiples=[1.00001,1.5,2,4,10],
                scope="Cartesian grid tests of rethermalized means. No proof between sampled offsets.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
