"""Independent longer-ring and finer-mesh check of a near-zero Binder sign.

Different Sobol streams from the pilot. Reuse the same streams at N=24,25
when the spin lengths, slice number and replicate counts agree.
"""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
from ft_tc_crossing_paths import (
    PATHS,TC,spectrum,run,stamp,metadata,require,T_of,
)

NAMES=(*PATHS,"crossing_refine")
BASESEED=8467061
# Use a direct finite spin ring on the small reference. For N>12 the
# spatial lengths (L-2,L-1,L) yield two estimates plus a raw-ring check.
SETS=(
    ((6,.12,6,16,10,46,(32,64,128)),(4,.12,4,16,10,44,(32,64,128))),
    ((24,1/12,8,16,9,40,(32,64,128)),),
    ((25,1/12,8,16,9,40,(32,64,128)),),
    ((24,1/12,9,12,8,36,(32,64,128)),),
    ((25,1/12,9,12,8,36,(32,64,128)),),
    ((24,1/12,10,6,6,34,(32,64)),(25,1/12,10,6,6,34,(32,64))),
    ((24,.08,8,10,8,42,(32,64,128)),(24,.085,8,10,8,42,(32,64,128))),
    ((32,.09,9,10,7,44,(32,64,128)),(64,.09,9,8,7,52,(32,64))),
    ((125,T_of(125,3),9,8,7,64,(32,64)),(216,T_of(216,3),9,8,7,64,(32,64))),
    ((32,TC,9,8,7,44,(32,64)),(64,TC,9,8,7,44,(32,64)),
     (216,TC,9,8,7,52,(32,64))),
)


def spec(n,T,L,m):
    return BASESEED+1000*L+m+100000*(n if T!=1/12 else 0)


def jobs(job_id,root,archive):
    table,checks=spectrum(archive)
    out=root/str(job_id)
    out.mkdir(parents=True,exist_ok=False)
    marker=out/"status.txt"
    stations=SETS[job_id]
    for index,(n,T,L,reps,power,k,meshes) in enumerate(stations):
        for m in meshes:
            def note(s):
                marker.write_text(f"{index+1}/{len(stations)} N{n} M{m} h{s}",encoding="ascii")
            note("0")
            seed=spec(n,T,L,m)
            cfg=metadata(NAMES)
            rings=(n,) if n==L else (L-2,L-1,L)
            cfg.update(n=n,T=T,seed=seed,rings=list(rings),slices=m,reps=reps,
                       power=power,k=k,spectrum=checks)
            sub=out/(str(index)+"_"+str(m))
            sub.mkdir()
            data=run(n,T,table,m,rings,reps,power,k,seed,note)
            require(np.all(np.isfinite(data["flags"])),"path diagnostics")
            stamp(sub,cfg,**data)
    marker.write_text("complete",encoding="ascii")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--id",type=int,required=True,choices=range(len(SETS)))
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    jobs(args.id,args.output,args.input)
