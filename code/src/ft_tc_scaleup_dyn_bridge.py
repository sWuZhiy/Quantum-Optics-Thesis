"""Independent finite-ring path reweighting at fixed cavity centroid.

Exact spin transfer product at every force realization, including all
orders beyond the quadratic action on a discrete imaginary-time mesh.
Use a dressed Gaussian proposal with antithetic scrambled Sobol points.
"""
import argparse
import math
import os
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.special import ndtri
from scipy.stats import qmc
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified
from ft_tc_scaleup_dyn import SOURCES
from ft_tc_scaleup_dyn_wick import DEFAULT,eigenblocks,kernels,gaussian,contractions

SEED = 3012701


def basis(m):
    """Real, orthonormal, zero-mean Fourier basis, lowest frequencies first."""
    steps = np.arange(m)
    rows,labels = [],[]
    for k in range(1,m//2+1):
        if 2*k==m:
            rows.append((-1.)**steps/np.sqrt(m))
            labels.append(k)
        else:
            for fn in (np.cos,np.sin):
                rows.append(np.sqrt(2/m)*fn(2*np.pi*k*steps/m))
                labels.append(k)
    return np.array(rows),np.array(labels)


def transfer(blocks,beta,m):
    """Spin propagator in the eigenbasis of the linear force operator V."""
    base = min(e[0] for _,e,_ in blocks)
    z = sum(mult*np.exp(-beta*(e-base)).sum() for mult,e,_ in blocks)
    rows = []
    for mult,e,v in blocks:
        levels,states = eigh(v)
        k = (states.T*np.exp(-beta*(e-base)/m))@states
        # V eigenvalues are integer or half integer, even within a sector.
        demand(np.max(abs(2*levels-np.rint(2*levels)))<1.e-9,"force spectrum")
        rows.append((mult/z,k,.5*np.rint(2*levels)))
    return rows


def ratios(rows,beta,paths):
    """Return Z[y]/Z[0] with paths already scaled by 1/sqrt(N)."""
    s,m = paths.shape
    answer = np.zeros(s)
    for w,k,levels in rows:
        diag = np.exp((-beta/m)*paths[:,:,None]*levels)
        p = k*diag[:,0,None,:]
        for r in range(1,m):
            p = (p@k)*diag[:,r,None,:]
        answer += w*np.trace(p,axis1=1,axis2=2)
    demand(min(answer)>0,"spin partition function")
    return answer


def setup(length,d,beta,g,h,m):
    blocks = eigenblocks(length,d,h)
    ker = kernels(blocks,beta,m)
    ell,cov,gap = gaussian(ker[0],length,beta,g)
    a = sum(contractions(ker,length,beta,cov))
    harmonic,labels = basis(m)
    freq = 2*(m/beta)*np.sin(np.pi*labels/m)
    free = 8*g*g*(m/beta)/(1+freq**2)
    scale = np.sqrt(cov[labels]/length)[:,None]*harmonic
    cost = .5*(cov[labels]/free-1.)
    return dict(logZ=ell,gap=gap,A=a),scale,cost,transfer(blocks,beta,m)


def antithetic(state,beta,points,chunk=128):
    _,scale,cost,rows = state
    y = points@scale
    penalty = (points*points)@cost
    out = []
    for start in range(0,len(points),chunk):
        r = y[start:start+chunk]
        ratios_both = ratios(rows,beta,np.concatenate((r,-r)))
        paired = np.mean(ratios_both.reshape(2,-1),axis=0)
        out.append(paired*np.exp(-penalty[start:start+chunk]))
    return np.concatenate(out)


def draw(m,power,seed):
    u = qmc.Sobol(d=m-1,scramble=True,seed=seed).random_base2(power)
    demand(np.min(u)>0 and np.max(u)<1,"normal transform")
    return ndtri(u)


SLICES = (16,32,64)
REPS = 8


def summary(data):
    per_rep = np.log(data[:,1])-np.log(data[:,0])
    return dict(log_averages=np.log(data.mean(axis=0)).tolist(),
                contrast=float(np.log(data[:,1].mean())-np.log(data[:,0].mean())),
                replicate_se=float(per_rep.std(ddof=1)/math.sqrt(len(per_rep))))


def block(length,delta,t,g,h,m,seed):
    states = [setup(length,delta,1/t,g,x,m) for x in (0.,h)]
    power = 10 if length==6 else 9
    partial,totals = [],[]
    low,high = 1.,1.
    for r in range(REPS):
        z = draw(m,power,seed+r)
        y = np.stack([antithetic(s,1/t,z) for s in states],axis=1)
        low,high = min(low,float(y.min())),max(high,float(y.max()))
        partial.append(y[:len(z)//2].mean(axis=0))
        totals.append(y.mean(axis=0))
    a,b = [q[0] for q in states]
    out = summary(np.array(totals))
    shade = (b["A"]-a["A"])/length
    print(delta,length,m,out["contrast"],"+/-",out["replicate_se"],"Wick",shade,flush=True)
    return dict(m=m,seed=seed,power=power,replicates=REPS,weights=np.array(totals).tolist(),
                min_weight=low,max_weight=high,points=[a,b],gaussian=b["logZ"]-a["logZ"],
                leading=shade,half=summary(np.array(partial)),full=out)


def run(folder=DEFAULT):
    cases = []
    paths = [folder/"dynamic.json",folder/"extension.json"]
    seed = SEED
    for delta,path in zip(("0.3985","0.3"),paths,strict=True):
        z = verified(path)["cases"][delta]["joint"]
        t,g,h = z["T"],z["g"],math.sqrt(z["x_ref"])
        for length in (6,8):
            rows = []
            for m in SLICES:
                rows.append(block(length,float(delta),t,g,h,m,seed))
                seed += REPS
            cases.append(dict(delta=delta,T=t,g=g,h=h,N=length,grids=rows))
    src = provenance((*SOURCES,"scaleup_dyn_wick","scaleup_dyn_bridge"),paths)
    src["seed"] = SEED
    return dict(**src,passed=True,numpy=np.__version__,scipy=scipy.__version__,cases=cases,
                method="Scrambled Sobol with antithetic force reversal and Gaussian importance "
                       "sampling on the zero-time-average oscillator paths.",
                scope="Full finite spin trace at fixed centroid for discrete time. Estimated "
                      "log correction beyond Gaussian, no bound on time or sampling errors.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,default=DEFAULT)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
