"""Lowest nonzero-momentum bands of periodic spin chains at zero-T coexistence."""
import argparse
import os
if __name__ == "__main__":
    for key in ("MKL_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"
import numpy as np
import scipy
import json
from scipy.optimize import brentq
from scipy.sparse import diags,coo_matrix
from scipy.sparse.linalg import eigsh
from ft_tc_scaleup_field_gap import Doublet,require
from ft_tc_scale_field import provenance
from ft_tc_global_report import write
from pathlib import Path

from ft_tc_global_report import ROOT
OLD=ROOT/'results/runs/2027-01-01-ft-tc-scaleup/field/gaps'

MODULES = ('global_report','scale_field','scaleup_field_gap','descent_gap')


class Periodic:
    """Represent rotations of binary words by a phase times their least member."""
    def __init__(self,n):
        require(6<=n<=18, 'ring range')
        self.n=n
        all_s=np.arange(1<<n,dtype=np.int32)
        rot=lambda y: ((y<<1)&((1<<n)-1)) + (y>>(n-1))
        least=all_s.copy()
        shifts=np.zeros_like(least)
        a=all_s
        for i in range(1,n):
            a=rot(a)
            shifts[a<least]=n-i
            np.minimum(least,a,out=least)
        reps=np.flatnonzero(all_s==least)
        labels=np.zeros_like(all_s)
        labels[reps]=np.arange(len(reps))
        which=labels[least]
        self.period=np.bincount(which)
        flips=(reps[:,None]^(1<<np.arange(n))).ravel()
        self.r=np.repeat(np.arange(len(reps)),n)
        self.c=which[flips]
        self.shift=shifts[flips]
        self.b=.4*np.array([int(t).bit_count() for t in reps^rot(reps)])
        self.z=np.array([int(t).bit_count() for t in reps])

    def block(self,j):
        require(0<=j<=self.n//2,'Fourier sector')
        k=2*np.pi*j/self.n
        valid=(self.period*j)%self.n==0
        scale=(self.period[self.r]/self.period[self.c])**.5
        values=.5*scale*np.exp(1j*k*self.shift)
        a=coo_matrix((values,(self.r,self.c)),shape=(len(valid),)*2).tocsr()[valid][:,valid]
        require(np.max(abs((a-a.getH()).data),initial=0)<2e-12,"Hermitian block")
        return self.b[valid],self.z[valid],(a+a.getH())*.5


def level(block,h,d):
    b,z,x=block
    ham=diags(b+d*z,format='csr')-x*h
    seed=np.exp(-.5*z)*(1+.4*np.cos(np.arange(len(b))))
    a,v=eigsh(ham,k=2,which="SA",tol=1e-13,v0=seed)
    p=np.argsort(a)
    a,v=a[p],v[:,p]
    res=np.linalg.norm(ham@v-v*a,axis=0)
    slope=-np.real((v[:,0].conj()@(x@v[:,0]))/(2*h))
    require(max(res)<1e-10 and a[1]-a[0]>1e-6,'momentum pair')
    return a[0],slope,a[1]-a[0],max(res)

def point(solver,d):
    h=brentq(lambda h:solver.joint((h,d))[0], .14 if d>=.35 else .24, .87, xtol=1e-13)
    return solver.evaluate(h,d)


def track(n,file):
    table=json.loads(file.read_bytes())
    require(table["passed"] and table["n"]==n, "reference")
    solver=Doublet(n)
    zero=solver.threshold()
    require(abs(zero["delta"]-table["root"]["delta"])<2e-9,"threshold comparison")
    ds=[.145,.1476931,.148,.15,.16,.175,.2,.25,.3,.35,.38]
    points=[zero]+[point(solver,d) for d in ds]
    for row in points:
        h,d=row["h"],row["delta"]
        e,de=solver.pair(h,d)
        row.update(E0=e[0],E0x=de[0]/(2*h),spectrum=[])
    r=Periodic(n)
    dims=[]
    for j in range(1,n//2+1):
        block=r.block(j)
        dims.append(len(block[0]))
        for row in points:
            h,d=row["h"],row["delta"]
            energy,v,s,res=level(block,h,d)
            gap=energy-row["E0"]
            require(gap>row["gap"],"band minimum")
            row["spectrum"].append(dict(j=j,k=2*np.pi*j/n,gap=gap,gap_x=v-row["E0x"],
                                      separation=s,residual=res))
    return dict(n=n,block_sizes=dims,root=points[0],fields=points[1:],
                zero_residual=solver.max_res,zero_split=solver.min_split)


def run():
    sizes=(10,12,14,16,18)
    files=[OLD/f"{n}.json" for n in sizes]
    info=provenance(MODULES,files)
    panels=[]
    for n,file in zip(sizes,files,strict=True):
        row=track(n,file)
        print(n,row["root"]["delta"],row["fields"][-1]["gap_x"],flush=True)
        panels.append(row)
    require(info==provenance(MODULES,files),"source changed")
    return dict(**info,passed=True,rings=panels,numpy=np.__version__,scipy=scipy.__version__,
                threads=1,scope="Discrete momenta at local periodic spin-ring stationary points.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
