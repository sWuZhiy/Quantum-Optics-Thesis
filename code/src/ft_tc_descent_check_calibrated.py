"""Two-size sign with the full zero-temperature interval and thermal calibration."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from scipy.special import ndtr
from ft_tc_descent_check_event import (BASE,LIMIT,FILES,SOURCE,GAIN,MODULES,Centroid,Reference,
                                       edge,required,estimate,events,provenance,inputs,
                                       verified,write,demand)
OFFSET = 1.e-10
ANCHOR = BASE/"anchor.json"
# Parameter settings include unsuccessful witnesses.
PLANS = [
    (.39,.125,.15,8000000,16000000,None),
    (.38,.12,.15,2000000,4000000,2/3),
    (.38,.12,.165,700000,1400000,.50),
    (.38,.12,.165,1000000,1250000,.50),
    (.38,.12,.165,1000000,1300000,.49),
    (.38,.12,.165,1000000,1350000,.47),
    (.38,.12,.165,950000,1400000,.47),
    (.38,.12,.165,900000,1450000,.48),
    (.38,.12,.165,900000,1500000,.48),
    (.38,.12,.165,850000,1550000,.48),
    (.38,.12,.165,850000,1600000,.49),
    (.38,.12,.165,850000,1700000,.50)]


def drift(estimate,offset):
    """Compare two physical spin-path laws after integrating out the oscillator."""
    g,n,t = estimate["g"],estimate["N"],estimate["T"]
    t0 = estimate["tail"]
    change = offset+OFFSET
    # Conditioned on the X-spin history the centroid noise has variance T/(2N).
    width = 6*np.sqrt(t/(2*n))
    omitted = t0["ratio"]*(t0["static"]+t0["shift"])+2*ndtr(-6.)
    radius = ((LIMIT/(4*g)+width)/g)**2
    sigma0 = radius/2+np.sqrt(omitted)
    sigma1 = np.sqrt(t0["ratio"]*t0["trace"]/n)/(4*g*g)
    tilt = (n/t)*change*(2*g+change)
    mixing = .5*tilt*np.exp(tilt)*(sigma0+sigma1)
    shift = change*np.sqrt(2*n/np.pi)
    return dict(change=change,centroid=sigma0,nonzero=sigma1,omitted=omitted,
                tilt=tilt,weight=mixing,shift=shift,total=mixing+shift)


def prepare(row,n,cal,info):
    approx = estimate(row,n,*info)
    val = Reference(row,n)
    change = drift(approx,cal["max_offset"])
    error = approx["total"]+change["total"]+2*val.error
    return val,dict(N=n,tv=approx["total"],drift=change,error=error,quad=val.error)


def witness(row,n,k,ratio,case,cal):
    platform = np.array(list(map(float,cal["P0"])))
    E = np.array(list(map(float,cal["contrast"])))
    side = cal["sign"]
    gate = .04 if ratio is None else ratio*np.sqrt(row["P0"])
    center = [Centroid(row,size,order=32).median(gate,False)["median"] for size in (n,k)]
    ext = (k*center[1]-n*center[0])/(k-n)-row["P0"]
    rel = abs(ext/(row["P"]-row["P0"])-1)
    results = []
    for gain in (0.,.0005,GAIN):
        windows = []
        for ref,item in case:
            pair = [edge(ref,gate,gain,s,item["error"]) for s in (-1,1)]
            windows.append(dict(**item,edges=pair))
        low,high = [np.array(v["edges"]) for v in windows]
        contrast = (k*high-n*low[::-1])/(k-n)-platform[::-1]
        margin = min(side*contrast)
        if margin>0:
            eps = .95*margin*(k-n)/(k+n)
            for v,(ref,item) in zip(windows,case):
                tests = []
                for sign,c in zip((-1,1),v["edges"]):
                    cut = np.sqrt(c+sign*eps)
                    a,b = events(ref,cut,gate,sign,gain)
                    count = required(a-item["error"],b+item["error"])
                    demand(count is not None,"positive margin")
                    tests.append(dict(side=sign,cut=cut,good=a,bad=b,shots=count))
                v.update(tests=tests,shots=max(z["shots"] for z in tests))
        results.append(dict(gain=gain,windows=windows,margin=margin,contrast=contrast.tolist(),
                            extra=eps if margin>0 else None))
    return dict(T=row["T"],g=row["g"],reference=row["P0"],baseline=platform.tolist(),
                E=E.tolist(),gate=gate,extension=ext,relative=rel,settings=results)


def run():
    rows = {(r["delta"],r["T"]):r for f in FILES[:2] for r in verified(f)["records"]
            if r["L"]==12}
    anchor = {(v["delta"],v["T"]):v for v in verified(ANCHOR)["records"]}
    fetch = inputs()
    trials = []
    for d,t,u,n,k,ratio in PLANS:
        pieces = []
        for temp in (t,u):
            row,cal = rows[d,temp],anchor[d,temp]
            case = [prepare(row,size,cal,fetch(row)) for size in (n,k)]
            pieces.append(witness(row,n,k,ratio,case,cal))
        costs = []
        for i in range(3):
            parts = [p["settings"][i] for p in pieces]
            ok = min(p["margin"] for p in parts)>0
            costs.append(sum(v["shots"] for p in parts for v in p["windows"]) if ok else None)
        print(d,n,k,ratio,costs,flush=True)
        trials.append(dict(delta=d,N=n,K=k,ratio=ratio,cost=costs,pair=pieces))
    demand(trials[2]["pair"][0]["settings"][0]["contrast"][-1]<0,"negative control")
    demand(all(trials[i]["cost"][-1] is not None for i in (0,1,8,11)),"main designs")
    return dict(**provenance((*MODULES,"descent_check_calibrated"),
                            [*SOURCE,*FILES,ANCHOR,BASE/"event.json"]),passed=True,
                threads=1,numpy=np.__version__,scipy=scipy.__version__,limit=LIMIT,
                offset=OFFSET,gain=[0.,.0005,GAIN],records=trials,
                scope="Full interval references and drift relative to true coexistence. "
                "Quantum comparison is conditional on floating inputs, not a directed proof.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
