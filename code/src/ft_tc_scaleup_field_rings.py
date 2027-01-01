"""All spin levels on finite periodic rings, with real dihedral blocks.

Each worker writes one thermal table per (Delta, length), no Fock cutoff
and no assumption about the location of either maximum.  This is a
finite-ring calculation of the spin free energy, not a finite-cavity ED.
"""
import argparse
from datetime import datetime, timezone
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import platform
import time

if __name__=="__main__":
    for k in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS","OMP_NUM_THREADS"):
        os.environ[k]="1"

import numpy as np
import scipy
from scipy.linalg import eigvalsh
from scipy.sparse import coo_matrix

BASE="012d6d373903a877e8312bd5668531dc5ca9962d"
FIELDS=("0","0.01","0.025","0.05","0.075","0.1","0.125","0.15","0.175","0.2",
        "0.225","0.25","0.275","0.3","0.325","0.34","0.35","0.36","0.37","0.38",
        "0.39","0.395","0.3985","0.3995","0.4","0.40005","0.4002","0.4003")
PANELS=(0,.12,.45,.85,1.45,2.75,8)
DEG=12


def demand(cond,why):
    if not cond:
        raise ValueError(why)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


@lru_cache(maxsize=1)
def sectors(n):
    """Cosine/sine partners in reflection-even sectors. At k=0,pi use both signs."""
    demand(3<=n<=14,"ring range")
    d=1<<n
    site=np.arange(d)
    rot=(2*site)%d+(site>>(n-1))
    rev=np.array([int(bin(d+a)[:2:-1],2) for a in range(d)])
    pop=np.array([a.bit_count() for a in range(d)])
    exchange=n-2*pop[site^rot]
    spin=2*pop-n
    act=np.ones(d,bool)
    orbits=[]
    for a in range(d):
        if not act[a]:
            continue
        members=[]
        b=a
        while act[b]:
            members.append(b)
            act[b]=False
            b=rot[b]
        m=np.asarray(members)
        act[rev[m]]=False
        shift=members.index(rev[a]) if rev[a] in members else None
        orbits.append((m,shift))

    blocks=[]
    for k in range(n//2+1):
        mult=1 if 2*k in (0,n) else 2
        for sign in ((1,-1) if mult==1 else (1,)):
            vectors=[]
            for parity in (0,1):
                rows,cols,vals,reps=[],[],[],[]
                for m,shift in orbits:
                    length=m.size
                    if k*length%n or pop[m[0]]%2!=parity:
                        continue
                    t=np.arange(length)
                    z=2*np.pi*k/n
                    if shift is None:
                        idx=np.r_[m,rev[m]]
                        bases=[f(z*t)*np.sqrt(mult/(2*length))
                               for f in ((np.cos,) if mult==1 else (np.cos,np.sin))]
                        modes=[np.r_[v,sign*v] for v in bases]
                    elif mult==2:
                        idx=m
                        modes=[np.cos(z*(t-shift/2))*np.sqrt(2/length)]
                    elif sign==(-1 if k>0 and shift%2 else 1):
                        idx=m
                        modes=[np.cos(z*t)/np.sqrt(length)]
                    else:
                        continue
                    for v in modes:
                        rows.extend(idx)
                        cols.extend([len(reps)]*idx.size)
                        vals.extend(v)
                        reps.append(m[0])
                width=len(reps)
                u=coo_matrix((vals,(rows,cols)),shape=(d,width)).tocsr()
                if width:
                    demand(abs((u.T@u).toarray()-np.eye(width)).max()<5e-13,"basis")
                vectors.append((u,np.asarray(reps,dtype=int)))
            (u,up),(v,down)=vectors
            reps=np.r_[up,down]
            if reps.size:
                x=(v.T@sum(u[site^(1<<i)] for i in range(n))).toarray()
                blocks.append((mult,exchange[reps],spin[reps],x))
    demand(sum(m*len(b) for m,b,_,_ in blocks)==d,"complete basis")
    return blocks


def levels(n,delta,h):
    energy,counts=[],[]
    for mult,b,z,x in sectors(n):
        diag=-.2*b+.5*delta*z
        if h!=0:
            matrix=np.zeros((diag.size,diag.size),order="F")
            np.fill_diagonal(matrix,diag)
            matrix[x.shape[1]:,:x.shape[1]]=(h/2)*x
            diag=eigvalsh(matrix,lower=True,driver="evr",check_finite=False,overwrite_a=True)
        energy.append(diag)
        counts.append(np.full(diag.size,mult))
    e=np.concatenate(energy)
    w=np.concatenate(counts)
    demand(abs(e@w)<1e-10*(1<<n),"trace")
    expected=n*(.04+(delta*delta+h*h)/4)
    demand(abs((e*e)@w/(1<<n)-expected)<2e-11,"second moment")
    return e,w


def temperatures():
    return np.r_[0,np.arange(1,4)*.0125,np.arange(20,141)*.0025,.375,.4,.45,.5,.65,.8]


def nodes(panels=PANELS,degree=DEG):
    u=.5-.5*np.cos(np.arange(degree)*np.pi/degree)
    return np.r_[np.concatenate([a+(b-a)*u for a,b in zip(panels,panels[1:])]),panels[-1]]


def thermal(e,w,n,t):
    """Return -f per site, T*s per site and projection gap."""
    e0=e.min()
    d=e-e0
    p=np.exp(-d[None,:]/t[1:,None])*w[None,:]
    z=p.sum(axis=1)
    log=t[1:]*np.log(z)
    gap=np.partition(np.repeat(e,w),1)[1]-e0
    return np.r_[-e0,-e0+log]/n,np.r_[0,log+(p@d)/z]/n,gap


def table(n,delta,panels=PANELS,degree=DEG):
    t=temperatures()
    x=nodes(panels,degree)
    data=[thermal(*levels(n,float(delta),np.sqrt(v)),n,t) for v in x]
    f,s,gap=(np.asarray(y) for y in zip(*data))
    return dict(n=n,delta=delta,T=t,x=x,pressure=f,Ts=s,gap=gap,
                panels=np.array(panels),degree=degree)


def stem(n,label):
    return label.replace(".","p")+"-"+str(n)


def calculate(n,labels,folder):
    folder.mkdir(exist_ok=False,parents=True)
    src="code/src/"+Path(__file__).name
    record=dict(base=BASE,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                J=-.2,omega=1,seed=None,driver="evr",threads=1,n=n,hashes={src:sha(__file__)},
                labels=list(labels),start=datetime.now(timezone.utc).isoformat(),samples={})
    path=folder/"status.json"
    def save(phase):
        record["phase"]=phase
        path.write_text(json.dumps(record,indent=2)+"\n",encoding="ascii",newline="\n")
    save("running")
    for label in labels:
        tic=time.perf_counter()
        fn=folder/(stem(n,label)+".npz")
        result=table(n,label)
        np.savez_compressed(fn,**result)
        record["samples"][fn.name]=dict(sha256=sha(fn),seconds=round(time.perf_counter()-tic,3))
        save("running")
        print(n,label,record["samples"][fn.name]["seconds"],flush=True)
    record["end"]=datetime.now(timezone.utc).isoformat()
    save("complete")


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--n",type=int,required=True)
    ap.add_argument("--jobs",type=int,default=1)
    ap.add_argument("--job",type=int,default=0)
    ap.add_argument("--fields",nargs="+",default=FIELDS)
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args()
    demand(0<=args.job<args.jobs<=len(args.fields),"partition")
    demand(all(x.replace(".","",1).isdigit() and 0<=float(x)<=1 for x in args.fields),"labels")
    calculate(args.n,args.fields[args.job::args.jobs],args.output)
