"""Cross-check event enclosure endpoints, pressure disks and known failure controls."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from ft_tc_descent_check_event import (BASE,MODULES,FILES,LIMIT,RADIUS,Reference,Centroid,
                                       polynomials,disk_bound,events,verified,provenance,
                                       demand,write,required)
CHECKS = [BASE/(key+".json") for key in
          ("point","mix","modes","space","gauss","bound","event","anchor","calibrated")]


def extension(row):
    D,_,_ = polynomials(row)
    sec = disk_bound(D.deriv(2),RADIUS)
    slope = D.deriv()(LIMIT)
    # D is even about 0. To the right of H it must stay above D(H).
    demand(slope>RADIUS*sec,"disk real part at outer edge")
    return dict(delta=row["delta"],T=row["T"],derivative=slope,second=sec,
                slack=slope-RADIUS*sec)


def test_law(row,law,previous,size,side):
    ref = Reference(row,size)
    drift = Centroid(row,size,order=32,end=LIMIT)
    worst = 0.
    errors = []
    for k,case in enumerate(law["settings"]):
        gain = case["gain"]
        result = case["windows"][side]
        tol = result["error"]
        guard = 1.e-13
        for j,sign in enumerate((-1,1)):
            # Move the exact-event threshold outwards by a small amount to
            # remove reliance on the stopping tolerance of the root solver.
            cut = np.sqrt(result["edges"][j]+sign*guard)
            a,b = events(ref,cut,law["gate"],sign,gain)
            demand(a-b>2*tol,"widened population endpoint")
            if "tests" in result:
                stored = result["tests"][j]
                c = stored["cut"]
                u,v = events(ref,c,law["gate"],sign,gain)
                demand(abs(stored["good"]-u)+abs(stored["bad"]-v)<1.e-12,"votes")
                demand(required(u-tol,v+tol)<=result["shots"]+1,"shot count")
            for h in (cut/(1+sign*gain),law["gate"]/(1-sign*gain)):
                pred = drift.integral(h)[0]/drift.norm[0]
                worst = max(worst,abs(pred-ref.above(h)))
        errors.append(result["error"])
    demand(worst<1.e-9,"old adaptive integration vs full Gaussian")
    return dict(N=size,probability=errors[0],quadrature_difference=worst,
                quadrature_bound=ref.error,guard=guard,
                edge_slack=abs(previous))


def run():
    docs = [verified(v) for v in CHECKS]
    rows = {(r["delta"],r["T"]):r for f in FILES[:2] for r in verified(f)["records"]
            if r["L"]==12}
    ext = [extension(row) for row in rows.values()]
    report = []
    for case in docs[-1]["records"]:
        n,k = case["N"],case["K"]
        for law in case["pair"]:
            d,t = case["delta"],law["T"]
            row = rows[d,t]
            gap = min(abs(x) for s in law["settings"] for x in s["contrast"])
            demand(gap>1.e-13*(k+n)/(k-n),"root tolerance propagation")
            rec = [test_law(row,law,gap,size,i) for i,size in enumerate((n,k))]
            report.append(dict(delta=d,T=t,N=n,K=k,gate=law["gate"],output=rec))
    print(len(report),min(v["slack"] for v in ext),
          max(u["quadrature_difference"] for v in report for u in v["output"]),flush=True)
    return dict(**provenance((*MODULES,"descent_check_anchor","descent_check_calibrated",
                               "descent_check_audit"),[*FILES,*CHECKS]),threads=1,passed=True,
                numpy=np.__version__,scipy=scipy.__version__,disks=ext,records=report,
                scope="Disk extension and event thresholds cross-checked in floating arithmetic.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
