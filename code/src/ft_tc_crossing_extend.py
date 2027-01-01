"""Recheck the centroid cutoff AFTER spatial extrapolation, for all 28 rows.

The original sweep used the unextended L-ring weight to skip points.
Keep those archives unchanged. Reconstruct the previously omitted weights
on the same quadrature mesh and extend the nonlinear average using the
original scramble (so the leave-one-out statistics remain meaningful).
"""
import argparse
from functools import lru_cache
import json
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
from scipy.special import logsumexp

import ft_tc_crossing_fixed as f
from ft_tc_crossing_survey import CODE,check_fixed,record,sha,metadata
from ft_tc_crossing_spectrum import require,sources

NAMES=(*CODE,"crossing_extend")


@lru_cache(None)
def action(T,L,k):
    """One field grid, before normalization or truncation."""
    h,w=f.grid(k)
    def log_z(r):
        er=[f.blocks(f.matrices_cache(r),x,True) for x in h]
        return np.array([np.log(sum(t*np.exp(-e/T).sum() for t,e,_ in s)) for s in er])
    a,b=log_z(L-1),log_z(L)
    gap=a-(1-1/L)*b
    require(gap.min()>0 and gap.max()<np.log(2)/L, "static root range")
    return h,w,b/L-h*h/(16*f.G*f.G*T),f.ratio_two(gap,L)


def probability(n,T,L,k):
    h,w,stat,r=action(T,L,k)
    p=stat+f.two_correction(r,n,L)
    v=n*(p-p.max())+np.log(w)
    return h,p,np.exp(v-logsumexp(v))


def expand(data,h,p,w,eps,fields,task):
    n,T,L,m,k=fields
    idx=np.searchsorted(h,data["h"])
    require(len(set(idx))==len(idx) and np.array_equal(h[idx],data["h"]),"reuse centroid")
    mask=np.ones(len(h),dtype=bool)
    mask[idx]=False
    require(np.abs(w[idx]/w[idx].sum()-data["weight"]).max()<2e-9,"old normalization")
    # Every formerly missing point above exp(-36) times the largest corrected
    # weight, even when the set of retained points is disconnected.
    missing=np.flatnonzero(mask & (w>=w.max()*np.exp(-eps)))
    kept=[w[idx].sum()*data[key] for key in ("base","full","half")]
    diag=np.copy(data["flags"])
    if len(missing):
        _,reps,power,_=f.config(task)
        draw=f.paths(m,reps,power,f.KSEED+2000*task+m)
        for j in missing:
            check,a,b,c,d=f.corrected(n,h[j],T,m,L,draw)
            require(abs(n*(check-p[j]))<2.e-9,"extended pressure")
            diag=np.maximum(diag,d)
            for i,v in enumerate((a,b,c)):
                kept[i]+=w[j]*v
    mask[missing]=False
    after=w[mask].sum()
    mass=w[idx].sum()
    # A common factor 1/(1-after) cancels in moments.
    new=dict(zip(("base","full","half"),kept,strict=True))
    return new,dict(previous=len(idx),added=missing.tolist(),lost_before=float(w.sum()-mass),
                    lost_after=float(after),flags=diag.tolist())

def run(root):
    path=root/"summary.json"
    s=json.loads(path.read_bytes())
    require(s["passed"] and not s["pilot_only"] and s["fixed_parameters"]==
            dict(Delta=f.D,g=f.G), "sweep")
    files=[path]
    out=[]
    eps=36
    for a in s["fixed"]:
        j,i=a["task"],a["index"]
        L,reps,power,k=f.config(j)
        n,t=f.CASES[j][i]
        T=f.TS[t]
        require((n,T,L)==(a["n"],a["T"],a["L"]), "sweep ordering")
        h,p,w=probability(n,T,L,k)
        vals,diag=[],[]
        for m in f.MESH:
            folder=root/"fixed"/"results"/str(j)/(str(i)+"_"+str(m))
            b=check_fixed(folder,files,k=k,L=L,seed=f.KSEED+2000*j+m,n=n,
                          T=T,reps=reps,power=power,slices=m)
            updated,d=expand(b,h,p,w,eps,(n,T,L,m,k),j)
            vals.append([v[None,:] for v in f.analyse(updated,n)])
            diag.append(d)
        require(all(d["added"]==diag[0]["added"] and d["lost_after"]<1e-13
                    and d["flags"][:2]==[0.,0.] for d in diag),"extension consistency")
        r=record(vals,n,T,L,f.MESH,j,i,True)
        r["previous_U"]=a["moments"][2]
        r["continuous_gaussian"]=a["continuous_gaussian"]
        r["centroid"]=diag
        print(j,i,n,T,L,len(diag[0]["added"]),round(r["previous_U"],8),
              round(r["moments"][2],8),round(r["continuous_gaussian"],8),flush=True)
        out.append(r)
    meta=metadata(NAMES)
    meta.pop("start")
    meta.update(delta=f.D,g=f.G,passed=True,cutoff=eps,
                stochastic_seeds="fixed records, same scramble over retained and new nodes")
    meta["hashes"].update({p.relative_to(root.parents[3]).as_posix():sha(p) for p in files})
    return dict(**meta,rows=out,scope="Finite-grid diagnostic, not a rigorous quadrature bound.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    result=run(args.input.resolve())
    with args.output.open("x",encoding="ascii",newline="\n") as stream:
        json.dump(result,stream,indent=1,allow_nan=False)
        stream.write("\n")
