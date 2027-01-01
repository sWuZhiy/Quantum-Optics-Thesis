"""Reduced-ring low-temperature diagnostic via a sparse two-level solve.

The reflection-even momentum-zero restriction of a ferromagnetic
transverse Ising ring contains a state at the first excitation energy.
See the accompanying proof; no identification of an infinite-chain
excitation from a finite ring is assumed.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform

if __name__=="__main__":
    for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS","OMP_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from scipy.optimize import brentq, root
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh


BASE="012d6d373903a877e8312bd5668531dc5ca9962d"
TARGETS=(.125,.145,.15,.16,.175,.2,.25,.3,.35)


def require(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


def basis(n):
    if not 4<=n<=22:
        raise ValueError("length")
    d=1<<n
    allstates=np.arange(d,dtype=np.int32)
    flip=np.zeros(d,np.int32)
    for j in range(n):
        flip=2*flip+((allstates>>j)&1)
    least=np.minimum(flip,allstates)
    rot=lambda a: ((a<<1)&(d-1))+(a>>(n-1))
    moving=least
    # Start from each orientation. Reflection and rotation do not commute.
    for a in (allstates,flip):
        moving=a
        for _ in range(n-1):
            moving=rot(moving)
            np.minimum(least,moving,out=least)
    reps=np.flatnonzero(least==allstates)
    labels=np.zeros(d,np.int32)
    labels[reps]=np.arange(reps.size)
    orbit=labels[least]
    size=np.bincount(orbit)
    m=len(reps)
    target=np.concatenate([orbit[reps^(1<<j)] for j in range(n)])
    row=np.tile(np.arange(m),n)
    data=np.sqrt(size[row]/size[target])
    x=coo_matrix((data,(row,target)),shape=(m,m)).tocsr()
    require(np.max(abs((x-x.T).data),initial=0.)<1e-12,"symmetry")
    require(max(abs(x@np.sqrt(size)-n*np.sqrt(size)))<1e-11,"flip direction")
    walls=np.array([int(i).bit_count() for i in reps^rot(reps)])
    up=np.array([int(i).bit_count() for i in reps])
    return n,.4*walls,up,(x+x.T)*.25,np.sqrt(size)


class Doublet:
    def __init__(self,n):
        self.n,self.b,self.z,self.flip,self.weight=basis(n)
        self.width=len(self.b)
        self.cache={}
        self.max_res=0.
        self.min_split=np.inf

    def pair(self,h,d):
        key=(float(h),float(d))
        if key not in self.cache:
            a=diags(self.b+d*self.z,format="csr")-h*self.flip
            # Explicit full-support vector with a weak deterministic modulation.
            v=self.weight*np.exp(-.5*self.z)*(1+.011*np.cos(np.arange(self.width)))
            e,w=eigsh(a,k=3,which="SA",v0=v,tol=5e-14,ncv=min(self.width,32))
            de=-np.sum(w*(self.flip@w),axis=0)
            res=np.max(np.linalg.norm(a@w-w*e,axis=0))
            require(res<2e-11 and e[2]-e[1]>1e-6,"Ritz pair")
            self.max_res=max(float(res),self.max_res)
            self.min_split=min(float(e[2]-e[1]),self.min_split)
            self.cache[key]=(e,de)
        return self.cache[key]

    def joint(self,v):
        h,d=v
        e,de=self.pair(h,d)
        return (h*de[0]-2*e[0])/self.n,(de[1]-de[0])/(2*h)

    def evaluate(self,h,d):
        e,de=self.pair(h,d)
        station,grad=self.joint((h,d))
        step=5e-5
        curvature=(self.joint((h+step,d))[0]-self.joint((h-step,d))[0])/(2*step)
        zh=e[1]-e[0]
        gap0=min(self.n*d,.8+d)
        require(abs(station)<5e-11 and curvature>0 and zh<gap0,"local maximum and gaps")
        p=-e[0]/self.n
        kappa=curvature*h/(4*p)
        return dict(delta=d,h=h,x=h*h,g=h/(4*np.sqrt(p)),P=p,gap=zh,normal_gap=gap0,
                    gap_x=grad,station=station,curvature=curvature,kappa=kappa)

    def at_field(self,d):
        h=brentq(lambda h:self.joint((h,d))[0],.24,.87,xtol=2e-12)
        return self.evaluate(h,d)

    def threshold(self):
        solution=root(self.joint,[.655,.148],tol=5e-12)
        require(max(abs(y) for y in self.joint(solution.x))<1e-10,"joint root")
        h,d=solution.x
        p=self.evaluate(h,d)
        errs=[]
        for u in (1e-3,2e-4,5e-5):
            def difference(a):
                lo,_=self.pair(h-a,d)
                hi,_=self.pair(h+a,d)
                return ((hi[1]-hi[0])-(lo[1]-lo[0]))/(4*h*a)
            errs.append([u,difference(u)])
        require(abs(errs[-1][1])<1e-7,"gap derivative check")
        p["derivative_checks"]=errs
        return p


def run(n,fields=TARGETS):
    now=lambda:datetime.now(timezone.utc).isoformat()
    start=now()
    obj=Doublet(n)
    result=obj.threshold()
    samples=[obj.at_field(d) for d in fields]
    src=Path(__file__)
    return dict(base=BASE,python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,
                J=-.2,omega=1,seed=None,threads=1,n=n,hashes={"code/src/"+src.name:
                hashlib.sha256(src.read_bytes()).hexdigest()},start=start,end=now(),passed=True,
                width=obj.width,pairs=len(obj.cache),max_residual=obj.max_res,
                min_split=obj.min_split,root=result,cases=samples)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--n",type=int,required=True)
    ap.add_argument("--output",type=Path,required=True)
    ap.add_argument("--fields",type=float,nargs="+",default=TARGETS)
    args=ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    args.output.parent.mkdir(exist_ok=True,parents=True)
    r=run(args.n,args.fields)
    with args.output.open("x",encoding="ascii",newline="\n") as f:
        json.dump(r,f,indent=2,allow_nan=False)
        f.write("\n")
    print(args.n,r["root"]["delta"],r["pairs"])
