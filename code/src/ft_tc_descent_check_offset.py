"""Population median bias at fixed nominal coupling, no detector error."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from ft_tc_descent_check_event import (BASE,MODULES,FILES,SOURCE,LIMIT,Reference,
                                       edge,estimate,inputs,verified,provenance,
                                       demand,write,Centroid)
from ft_tc_descent_check_bound import transfer
DESIGN = BASE/"calibrated.json"


def gaussian_error(row,n,space):
    # The exact quadratic response is the Taylor coefficient at zero perturbation.
    a = transfer(space,n,s=0.)
    rate = a["a"]
    upper = 8*row["g"]**2/(4*np.pi**2*row["T"])
    # For M=sum X_k (independent exponentials), log E exp(aM)
    # <= a E M / (1-a max E X_k), under the kinetic free bridge.
    demand(2*rate*upper<1,"integrable change of covariance")
    logmass = rate*(8*row["g"]**2/(12*row["T"]))/(1-2*rate*upper)
    return dict(**a,logmass=logmass,tv=np.expm1(logmass))


def interval(ref,gate,loss):
    return np.array([edge(ref,gate,0.,s,loss) for s in (-1,1)])


def compare(row,info,n,gate):
    ref = Reference(row,n)
    nominal = edge(ref,gate,0.,1,0.)
    closed = estimate(row,n,*info)
    quadratic = gaussian_error(row,n,info[1])
    qerr = 2*ref.error+1.e-11
    true = interval(ref,gate,closed["total"]+qerr)
    gaussian = interval(ref,gate,quadratic["tv"]+closed["fit"]["total"]+qerr)
    old = Centroid(row,n,order=32).median(gate)
    return dict(N=n,quadratic=quadratic,integration=qerr,full=true.tolist(),
                gaussian=gaussian.tolist(),nominal=nominal,hermite=old["median"],
                first=old["shift"],tv=closed["total"])


def two(row,info,n,k,gate):
    a,b = [compare(row,info,j,gate) for j in (n,k)]
    def ext(label):
        x,y = np.array(a[label]),np.array(b[label])
        values = (k*y-n*x[...,::-1])/(k-n) if x.ndim else (k*y-n*x)/(k-n)
        return values-row["P0"]
    full,gauss = ext("full"),ext("gaussian")
    nominal,old = ext("nominal"),ext("hermite")
    wick = (k*b["first"]-n*a["first"])/(k-n)
    return dict(delta=row["delta"],T=row["T"],g=row["g"],N=n,K=k,gate=gate,
                P0=row["P0"],sizes=[a,b],full=full.tolist(),gaussian=gauss.tolist(),
                nominal=nominal,hermite=old,wick=wick,vs_nominal=(full-nominal).tolist(),
                vs_hermite=(full-old).tolist(),vs_finite=(full-gauss[::-1]).tolist())


def run():
    rows = {(r["delta"],r["T"]):r for f in FILES[:2] for r in verified(f)["records"]
            if r["L"]==12}
    fetch = inputs()
    out = []
    for spec in verified(DESIGN)["records"]:
        for law in spec["pair"]:
            row = rows[spec["delta"],law["T"]]
            item = two(row,fetch(row),spec["N"],spec["K"],law["gate"])
            if spec["K"] in (1700000,16000000,4000000):
                print(row["delta"],row["T"],item["wick"],item["vs_finite"],flush=True)
            demand(abs(item["hermite"]-law["extension"])<1e-12,"same estimator")
            out.append(item)
    return dict(**provenance((*MODULES,"descent_check_offset"),[*FILES,*SOURCE,DESIGN]),
                passed=True,numpy=np.__version__,scipy=scipy.__version__,threads=1,
                limit=LIMIT,records=out,scope="Fixed nominal coupling and ideal readout. "
                "Full physical law compared with finite-N Gaussian truncated in centroid. "
                "Numerical substitution, not a rounded certificate.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
