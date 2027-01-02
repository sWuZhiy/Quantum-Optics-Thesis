"""Smaller two-size test at an alternative gate and two later temperatures."""
import argparse
import os
from pathlib import Path
if __name__=="__main__":
    for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"
import numpy as np
import scipy
from ft_tc_descent_bias_readout import (
    MODULES,FILE,OUTPUT,kernel,stress,verified,provenance,write,demand
)


def analyze(rows):
    ref = rows[-1]
    d,t = ref["delta"],ref["T"]
    demand(d==.38 and [u["L"] for u in rows]==[8,10,12],"length sweep")
    target = np.sqrt(ref["P0"])*.5
    values = []
    for n in (700000,750000,800000,825000,850000,875000,900000,1000000):
        result = kernel(ref,n,target,order=32)
        neighbors = [kernel(ref,n,k*target,False,order=24)["ext"] for k in (.98,1.02)]
        values.append(dict(**result,neighbors=neighbors))
    checks = []
    for n in (825000,850000):
        y = next(v for v in values if v["N"]==n)
        crosses = [kernel(v,n,target,order=32) for v in rows[:2]]
        crosses.extend([kernel(ref,n,target,order=32,coarse=True),
                        kernel(ref,n,target,order=40,end=.375)])
        delta = [abs(v["ext"]-y["ext"]) for v in crosses]
        change = [abs(v["correction"]-y["correction"]) for v in crosses]
        demand(max(delta)<1e-6 and max(change)<1e-13,"refinement")
        trial = [stress(ref,n,target,epsilon) for epsilon in (0.,.0005,.001)]
        checks.append(dict(N=n,alternative=crosses,drift=delta,shift_drift=change,gain=trial))
    return dict(delta=d,T=t,gate=target,rows=values,checks=checks)


def run():
    files = [FILE,OUTPUT/"late.json"]
    data = {}
    for name in files:
        doc = verified(name)
        demand(doc["passed"],"profile")
        for r in doc["records"]:
            if r["delta"]==.38:
                data.setdefault(r["T"],[]).append(r)
    records = []
    for rows in data.values():
        v = analyze(rows)
        records.append(v)
        print(v["T"],[x["gain"][-1]["robust_radius"] for x in v["checks"]],flush=True)
    return dict(**provenance((*MODULES,"descent_bias_late","descent_bias_small"),files),
                passed=True,numpy=np.__version__,scipy=scipy.__version__,threads=1,
                records=records,scope="Post-selected design after a pilot grid. "
                "Only the formal non-Gaussian terms are included, no full quantum bound.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
