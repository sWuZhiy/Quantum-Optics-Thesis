"""Cost of reading both contrasts at each of the two peak temperatures."""
import os
if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"
import argparse
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from ft_tc_scaleup_screen import sample, solve, CODE, SOURCES, SRC
from ft_tc_scaleup_mix import Mixture, curve, Table, Wider
from ft_tc_upper_join import verified
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_global_report import write


def plan(m, eps):
    def excess(tau):
        return max(abs(m.infinite(tau)-1)) - .4*eps
    hi = m.t*1.e-6
    while excess(hi)<0:
        hi *= 1.3
        demand(hi < .04*m.t, "window")
    tau = brentq(excess, hi*1.e-3, hi, xtol=1.e-15)
    row = m.threshold(tau, eps=eps)
    demand(row and row["stable_scan"], "unstable size")
    return dict(tau=tau, inf=m.infinite(tau).tolist(), threshold=row)


def run(root):
    paths = [root/p for p in ("thermal/screen.json", "field/scan.json", "thermal/rings.json",
                              "thermal/wide.json", "dyn/dynamic.json", "dyn/extension.json")]
    screen, scan, r, w, d, e = map(verified, paths)
    out = {}
    for label, eps in (("0.39",.01),("0.395",.02),("0.3985",.05),("0.35",.001),("0.3",.0001)):
        s = screen["cases"][label]
        demand(s["range"][0]>eps,"comparison margin")
        cut = next(v["raw"][-1] for v in scan["cases"] if v["label"]==label)
        profiles = {}
        models = []
        for tag in ("P","Q"):
            extra = {}
            if label in r["cases"]:
                rows = r["cases"][label]
                dyn = d["cases"][label][tag]
                anchor = r["settings"][label][tag]
                pair = [Mixture(anchor,curve(z,tag)[0],dyn) for z in rows[-2:]]
            else:
                if label in w["cases"]:
                    rows = w["cases"][label]
                    dyn = e["cases"][label][tag]
                else:
                    v = cut[tag+"_peak"]
                    dyn = solve(label,tag,(v["T"],v["x"]**.5,v["g"]))
                    rows = [sample(label,tag,v,L) for L in (12,13)]
                    extra.update(thermal=rows, mode=dyn)
                pair = [Wider(Table(z,tag),dyn) for z in rows[-2:]]
            models.append(pair[1])
            prev, cur = [plan(z,eps) for z in pair]
            profiles[tag] = dict(anchor=pair[1].s, plan=cur, previous=prev, **extra)
            print(label,tag,eps,cur["tau"],cur["threshold"]["N"],flush=True)
        N = max(v["plan"]["threshold"]["N"] for v in profiles.values())
        test = {}
        for tag, m in zip(("P","Q"),models,strict=True):
            rec = profiles[tag]["plan"]
            calc = m.estimator(rec["tau"])
            vals = [calc(N*z)[0] for z in np.geomspace(1.00001,10,32)]
            err = float(np.max(np.abs(np.array(vals)-1)))
            demand(err<eps, "common size")
            test[tag] = dict(error=err, ratio=vals[0].tolist())
        out[label] = dict(eps=eps, stations=profiles, common=N, test=test)
    code = tuple(dict.fromkeys((*CODE,*SOURCES,*SRC,"scaleup_dyn_extension","scaleup_screen","scaleup_pair")))
    return dict(**provenance(code,paths), cases=out, passed=True,
                scope="Two calibrated stations, thermodynamic zero-temperature reference. Means only.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
