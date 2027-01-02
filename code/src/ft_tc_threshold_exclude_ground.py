"""Refine the T=0 lower optical comparison on the old candidate interval."""
import argparse
from fractions import Fraction as F
import gzip
import json
import os
from pathlib import Path
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"
import numpy as np
import scipy

from ft_tc_descent_again_reference import (Orbit, DS, FIELD, DC, L, H, REF, verified, sha,
    SOURCES, provenance, demand, write)
from ft_tc_descent_again_zero import BASE

CODE=(*SOURCES,"threshold_exclude_ground")
CUT=F(".65415")
TRIAL=F(".654241")
UPPER=18
LOWER=19
SCALE=10**14


def nodes():
    x=[CUT]
    while x[-1]>L:
        x.append(max(L,F(round((TRIAL-F("1.22")*(TRIAL-x[-1]))*10**8),10**8)))
    return x


def solve(get):
    demand(L<CUT<TRIAL<H,"old support")
    high=Orbit(LOWER+1)
    ray=get(high,DC,TRIAL)
    low=Orbit(LOWER)
    ring=Orbit(UPPER)
    grid=nodes()
    rows=[]
    slopes=[]
    for d in DS:
        y=low.energy(get(low,d,TRIAL),d,TRIAL)
        v=high.ray(ray,d,TRIAL)
        slope=F((y-v)*SCALE//(TRIAL*TRIAL)-1,SCALE)
        slopes.append(slope)
        values=[ring.energy(get(ring,d,h),d,h) for h in grid]
        z=[e/UPPER+slope*h*h for e,h in zip(values,grid,strict=True)]
        margins=[min(p,q)-slope*(x-y)**2/4 for p,q,x,y in zip(z,z[1:],grid,grid[1:])]
        demand(min(margins)>0,"chord "+str((d,float(min(margins)))))
        rows.append(dict(d=str(d),m=str(slope),lower=str(y),upper=str(v),
                         energies=list(map(str,values)),margins=list(map(str,margins))))
    bound=F(min(slopes)*CUT*CUT*10**12//1,10**12)
    demand(bound>REF,"improvement")
    return dict(cut=str(CUT),trial=str(TRIAL),P0=str(bound),edges=list(map(str,grid)),rows=rows)


def run(folder,replay):
    reference=BASE/"reference.json"
    info=provenance(CODE,[reference])
    old=verified(reference)
    demand(old["passed"] and list(map(F,old["d"]))==list(DS) and
           list(map(F,old["support"]))==[L,H] and F(old["reference"][0])==REF,"old support")
    folder.mkdir(exist_ok=True,parents=True)
    rays=folder/"rays.jsonl.gz"
    with gzip.open(rays,"rt" if replay else "xt",encoding="ascii",newline="\n") as stream:
        def get(g,d,h):
            key=[g.n,str(d),str(h)]
            if replay:
                k,v=json.loads(next(stream))
                demand(k==key,"ray identity")
            else:
                v=g.propose(d,h)
                stream.write(json.dumps([key,v],separators=(",",":"))+"\n")
            return v
        out=solve(get)
        if replay:
            demand(not stream.read(),"unused ray")
    out.update(delta=list(map(str,DS)),sizes=[UPPER,LOWER,LOWER+1],payload=sha(rays))
    dest=folder/"ground.json"
    demand(info==provenance(CODE,[reference]),"source drift")
    if replay:
        record=verified(dest)
        demand(record["passed"] and all(record[k]==v for k,v in out.items()),"integer replay")
    else:
        write(dest,dict(**info,**out,passed=True,numpy=np.__version__,scipy=scipy.__version__,
                        threads=1,scope="Uniform lower bound on every ground optical jump."))
    print(out["P0"],flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--folder",type=Path,required=True)
    ap.add_argument("--replay",action="store_true")
    opts=ap.parse_args()
    run(opts.folder.resolve(),opts.replay)
