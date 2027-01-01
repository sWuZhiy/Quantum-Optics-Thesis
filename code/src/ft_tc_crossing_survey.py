"""Audit and reduce the independent imaginary-time studies.

All convergence fields are diagnostics. They are not confidence limits
on Trotter, Hilbert-space, or spatial extrapolation errors.
"""
import argparse
import json
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import ft_tc_crossing_fixed as fixed
from ft_tc_crossing_spectrum import (
    BASE,TC,THERMAL,DELTA,G,load,require,sha,sources,metadata,
)
from ft_tc_crossing_pilot import row,log_traces,spectrum
from ft_tc_crossing_paths import STUDY,SLICES,SEED,PATHS,analyse
from ft_tc_crossing_refine import SETS,spec,NAMES as REFINED


CODE=(*REFINED,"crossing_fixed","crossing_survey")


def packet(group,record,files,**fields):
    for key,data in dict(J="-0.2",omega="1",cold_scale=THERMAL,**fields).items():
        require(record[key]==data,f"{group} {key}")
    files.extend([group/"record.json",group/"table.npz"])


def resolved(root,files):
    """Small spin-photon spectra with three successive photon cutoffs."""
    data={}
    results=[]
    for n in (4,6,8):
        folder=root/"light"/"results"/f"ed{n}"
        record,d=load(folder)
        packet(folder,record,files,n=n,seed=None)
        vals=d["moments"]
        require(vals.shape==(3,4,4) and list(d["levels"])==[12,18,24] and
                list(d["T"])==[.12,.16,TC,.25] and np.isfinite(vals).all(),"ED dimensions")
        changes=np.max(abs(np.diff(vals[:,:,:3],axis=0)),axis=1)
        results.append(dict(N=n,cutoff_changes=changes.tolist(),
                            last_occupation_max=float(vals[-1,:,-1].max())))
        for t,res in zip(d["T"],vals[-1],strict=True):
            data[n,t]=res[:3]
    return results,data


def estimate(vals,j):
    """O(m^-2) extrapolation and independent-stream sampling error."""
    a,b=vals[-2:]
    extrap=(4*b[1][j]-a[1][j])/3
    se=np.sqrt(16*b[2][j]**2+a[2][j]**2)/3
    half=(4*b[3][j]-a[3][j])/3
    quad=(4*b[0][j]-a[0][j])/3
    prev=None
    if len(vals)>2:
        prev=(4*a[1][j]-vals[-3][1][j])/3
    return dict(moments=extrap.tolist(),sampling=se.tolist(),
                half_difference=(half-extrap).tolist(),quadratic=quad.tolist(),
                finest_change=(b[1][j]-extrap).tolist(),
                step_change=(prev-extrap).tolist() if prev is not None else None)


def record(vals,n,temp,L,meshes,task,index,fixed_point=False):
    # Preferred interpolation uses (L-1,L), not the raw periodic L trace.
    which=0 if n==L or fixed_point else 1
    best=estimate(vals,which)
    checks=None
    if which:
        checks=dict(shorter=estimate(vals,0),unextended=estimate(vals,2))
    u=[v[1][which,2] for v in vals]
    return dict(task=task,index=index,n=n,T=temp,L=L,slices=list(meshes),U=u,
                spatial=checks,**best)


def pilot(root,archive,files,ed,refine):
    rows=[]
    folder=root/("refine" if refine else "paths")/"results"
    for task,stations in enumerate(SETS if refine else STUDY):
        require((folder/str(task)/"status.txt").read_text().strip()=="complete","worker")
        for i,station in enumerate(stations):
            n,T,L,reps,power,k=station[:6]
            meshes=station[6] if refine else SLICES
            vals=[]
            flags=[]
            end=[]
            for m in meshes:
                path=folder/str(task)/(str(i)+"_"+str(m))
                meta,data=load(path,REFINED if refine else PATHS)
                draws=spec(n,T,L,m) if refine else SEED+task*10000+i*100+m
                lengths=[n] if n==L else [L-2,L-1,L]
                packet(path,meta,files,n=n,T=T,slices=m,reps=reps,power=power,k=k,
                       seed=draws,spectrum=archive,rings=lengths)
                require(all(np.isfinite(x).all() for x in data.values()) and
                        data["mean"].shape==(len(lengths),reps,3),"finite dynamic moments")
                vals.append(analyse(data,n))
                flags.append(data["flags"].max(axis=0))
                end.append(float(data["tail"]))
            result=record(vals,n,T,L,meshes,task,i)
            result.update(max_flags=np.max(flags,axis=0).tolist(),tail=max(end))
            if n==L:
                result.update(ED=ed[n,T].tolist(),ED_change=(result["moments"]-ed[n,T]).tolist())
            rows.append(result)
    return rows


def continuous(table,stations):
    """Independent Gaussian convergence diagnostics. T=.08 lies outside grid."""
    output=[]
    for n,T in sorted({(v["n"],v["T"]) for v in stations}):
        if n<=8 or 1/T>12:continue
        l=log_traces(table,1/T)
        base,p=row(table,l,n,T)
        tests=dict(static_upper={"spatial":"upper"},static_pair={"spatial":"pair"},
                   short_static={"L":11},short_dynamic={"H":9},undressed={"dress":False},
                   order={"order":3},h_stride={"stride":2},beta_stride={"bstride":2},
                   integration={"k":16},tail={"cutoff":1.25},modes={"modes":8})
        variations={key:float(row(table,l,n,T,**arg)[0][2,2]-base[2,2])
                    for key,arg in tests.items()}
        output.append(dict(n=n,T=T,zero=base[0].tolist(),bare=base[1].tolist(),
                           dressed=base[2].tolist(),response=variations,**p))
    return output


def check_fixed(path,files,**fields):
    meta=json.loads((path/"record.json").read_bytes())
    file=path/"table.npz"
    require(meta["passed"] and meta["base"]==BASE and sha(file)==meta["payload"]
            and meta["hashes"]==sources(fixed.NAMES),"fixed hashes")
    packet(path,meta,files,delta=fixed.D,g=fixed.G,**fields)
    with np.load(file,allow_pickle=False) as z:
        d={k:z[k] for k in z}
    require(all(np.isfinite(q).all() for q in d.values()),"fixed data")
    return d


def fixed_study(root,files):
    folder=root/"fixed"/"results"
    rows=[]
    for j,stations in enumerate(fixed.CASES):
        L,reps,power,k=fixed.config(j)
        require((folder/str(j)/"status.txt").read_text().strip()=="complete","fixed worker")
        for i,(n,s) in enumerate(stations):
            vals=[]
            flags=[]
            for m in fixed.MESH:
                d=check_fixed(folder/str(j)/(str(i)+"_"+str(m)),files,k=k,L=L,
                         seed=fixed.KSEED+2000*j+m,n=n,T=fixed.TS[s],reps=reps,
                         power=power,slices=m)
                require(d["full"].shape==(reps,3) and abs(d["weight"].sum()-1)<1e-8
                        and (d["weight"]>0).all(),"fixed measures")
                flags.append(d["flags"])
                vals.append([v[None,:] for v in fixed.analyse(d,n)])
            r=record(vals,n,fixed.TS[s],L,fixed.MESH,j,i,True)
            r.update(max_flags=np.max(flags,axis=0).tolist())
            rows.append(r)
    sweeps=[]
    for i,(k,last,response) in enumerate(fixed.SWEEP,len(fixed.CASES)):
        d=check_fixed(folder/str(i),files,k=k,L=last,dynamic=response,seed=None)
        require(list(d["T"])==list(fixed.TS) and np.array_equal(d["n"],fixed.NS)
                and d["estimates"].shape==(2,len(fixed.NS),4,3),"continuous sweep")
        sweeps.append(d["estimates"])
    drift=np.abs(sweeps[1]-sweeps[0])
    upper=np.abs(sweeps[1][:,:,2,:]-sweeps[1][:,:,3,:])
    curves=[]
    for s,T in enumerate(fixed.TS):
        y=sweeps[1][s,:,2,2]
        z=np.where(y[:-1]*y[1:]<=0)[0]
        u=np.argmin(y)
        curves.append(dict(T=T,crossing=[[int(fixed.NS[i]),int(fixed.NS[i+1])] for i in z],
                    sampled_min_n=int(fixed.NS[u]),sampled_min_U=y[u],
                    grid_diff=float(drift[s,:,2,2].max()),ritz_diff=float(upper[s,:,2].max()),
                    n=fixed.NS.tolist(),U=y.tolist(),centroid=sweeps[1][s,:,0,2].tolist()))
        for r in rows:
            if T==r["T"]:
                if r["n"] in fixed.NS:
                    r["continuous_gaussian"]=float(y[np.where(fixed.NS==r["n"])[0][0]])
    return rows,curves

def run(root,pilot_only=False):
    files=[]
    table,archive=spectrum(root/"spectrum"/"results")
    for name in archive:
        folder=root/"spectrum"/"results"/name
        packet(folder,json.loads((folder/"record.json").read_bytes()),files,seed=None)
    cutoff,ed=resolved(root,files)
    rows=pilot(root,archive,files,ed,False)
    refined=[] if pilot_only else pilot(root,archive,files,ed,True)
    gaussian=continuous(table,rows+refined)
    rounded,curves=([],[]) if pilot_only else fixed_study(root,files)
    flags=np.max([v["max_flags"] for v in rows+refined+rounded],axis=0)
    shifts=[max(abs(np.array(v["ED_change"]))) for v in rows+refined if "ED" in v]
    print("pilot/refined/fixed",len(rows),len(refined),len(rounded),flush=True)
    print("flags",flags,"max abs ED drift over q2/q4/U",max(shifts),flush=True)
    require(len(files)==len(set(files)) and len(ed)==12 and len(rows)==22,"coverage")
    meta=metadata(CODE)
    meta.pop("start")
    meta.update(passed=True,stochastic_seeds="every record.json of paths, refine, fixed",
                pilot_only=pilot_only)
    meta["hashes"].update({p.relative_to(root.parents[3]).as_posix():sha(p) for p in files})
    return dict(**meta,cutoff=cutoff,pilot=rows,refined=refined,continuous=gaussian,
           fixed_parameters=dict(Delta=fixed.D,g=fixed.G),fixed=rounded,curves=curves,
           scope="Numerical diagnostics. No rigorous small-N threshold. "
                 "Rows sharing a scramble or a reference archive are not independent.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--pilot-only",action="store_true")
    args=cli.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    result=run(args.input.resolve(),args.pilot_only)
    with args.output.open("x",encoding="ascii",newline="\n") as f:
        json.dump(result,f,indent=1,allow_nan=False)
        f.write("\n")
