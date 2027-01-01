"""Fixed-centroid ratio by Fourier inversion of a shifted spin source.

The source acts on the bounded spin operator. Shift the oscillator BEFORE
projecting the Fock space. A total parity phase makes each non-Hermitian
matrix real. There are no time slices or sampled paths in this method.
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
from scipy.linalg import eigvals,eigvalsh
from scipy.special import logsumexp
from ft_tc_global_report import write,sha,ROOT
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified
from ft_tc_scaleup_dyn import SOURCES,J,standing_sectors
from ft_tc_scaleup_dyn_wick import DEFAULT


def sources(n,delta,beta,g,levels):
    matrices = []
    coupling = math.sqrt(8/n)*g
    for mult,pieces,x in standing_sectors(n):
        field = np.zeros((sum(x.shape),sum(x.shape)))
        u = x.shape[0]
        field[:u,u:] = x/2
        shift = field-field.T
        field += field.T
        diag = np.concatenate([J*b.diagonal()+delta*s.diagonal()/2 for b,s in pieces])
        lower = np.diag(np.sqrt(np.arange(1,levels)),-1)
        h = np.kron(np.eye(levels),np.diag(diag))
        h += np.kron(np.diag(np.arange(levels)),np.eye(len(diag)))
        h += (2*g/np.sqrt(n))*np.kron(lower+lower.T,field)
        src = coupling*np.kron(np.diag((-1.)**np.arange(levels)),shift)
        matrices.append((mult,-beta*h,src))
    demand(sum(m*len(a) for m,a,_ in matrices)==(1<<n)*levels,"full ring dimension")
    return matrices


def trace(matrices,k):
    val = 0j
    for mult,base,source in matrices:
        a = base+k*source
        e = eigvalsh(a,overwrite_a=True,check_finite=False) if not k else eigvals(
            a,overwrite_a=True,check_finite=False)
        val += mult*np.exp(e).sum()
    demand(abs(val.imag)<1.e-10*max(1.,abs(val.real)),"complex trace residual")
    return val.real


def spin_log(n,delta,beta,h):
    terms = []
    for mult,pieces,x in standing_sectors(n):
        z = np.diag(np.concatenate([J*b.diagonal()+delta*s.diagonal()/2 for b,s in pieces]))
        u = x.shape[0]
        z[:u,u:] = h*x/2
        z[u:,:u] = h*x.T/2
        terms.extend(math.log(mult)-beta*eigvalsh(z))
    return float(logsumexp(terms))


CUTS = (20,24)


def geometry(beta,g,n,h,safety=40.):
    # The centroid is a mixture of Gaussians of variance 1/beta with
    # |conditional mean| <= sqrt(2*N)*g. Images and high k tails follow
    # from the Gaussian; these do not bound the Fock space error.
    sigma = beta**(-.5)
    q = h/(math.sqrt(8/n)*g)
    limit = math.sqrt(2*n)*g
    period = limit+q+math.sqrt(2*safety)*sigma
    dk = 2*math.pi/period
    last = math.ceil(math.sqrt(2*beta*safety)/dk)
    alpha = dk**2/(2*beta)
    alias = (2*math.sqrt(beta/(2*math.pi))*math.exp(-safety)/
             (1-math.exp(-beta*period*period/2)))
    tail = (2/period*math.exp(-alpha*(last+1)**2)/(1-math.exp(-alpha*(2*last+3))))
    return dict(q=q,limit=limit,period=period,dk=dk,last=last,
                alias_diagnostic=alias,tail_diagnostic=tail)


def invert(n,delta,beta,g,h,levels):
    geom = geometry(beta,g,n,h)
    mats = sources(n,delta,beta,g,levels)
    z = trace(mats,0.)
    nu = geom["dk"]*np.arange(1,geom["last"]+1)
    chi = np.array([trace(mats,k)/z for k in nu])
    demand(max(abs(chi))<1+1.e-9,"bounded source")
    q = geom["q"]
    def density(x):
        return float((1+2*np.sum(chi*np.exp(-nu**2/(2*beta))*np.cos(nu*x)))/geom["period"])
    p0,pc = density(0.),density(q)
    demand(min(p0,pc)>0,"positive centroid densities")
    spin = spin_log(n,delta,beta,h)-spin_log(n,delta,beta,0.)
    contrast = math.log(pc/p0)+.5*beta*q*q-spin
    return dict(levels=levels,geometry=geom,log_partition=math.log(z),sources=chi.tolist(),
                p_0=p0,p_c=pc,spin_log_ratio=spin,contrast=contrast)


def run(folder=DEFAULT):
    cases = []
    files = [folder/"dynamic.json",folder/"extension.json",folder/"wick.json"]
    wick = verified(files[-1])
    for d,path in zip(("0.3985","0.3"),files[:2],strict=True):
        data = verified(path)["cases"][d]
        for label in (("joint",) if d=="0.3985" else ("joint","P")):
            row = data[label]
            beta,g,h = 1/row["T"],row["g"],math.sqrt(row["x_ref"])
            measured = wick["cases"][d][label]["points"]
            for n in (6,8):
                records = []
                for levels in CUTS:
                    val = invert(n,float(d),beta,g,h,levels)
                    print(d,label,n,levels,val["contrast"],flush=True)
                    records.append(val)
                def point(z):
                    return next(p for p in z["rows"] if p["L"]==n)
                low,high = map(point,measured)
                ell = high["exact_gaussian"]-low["exact_gaussian"]
                first = (high["richardson"][-1]["A"]-low["richardson"][-1]["A"])/n
                diff = records[-1]["contrast"]-ell
                shift = abs(records[-1]["contrast"]-records[0]["contrast"])
                demand(shift<1.e-6,"level drift")
                cases.append(dict(N=n,delta=d,label=label,T=row["T"],g=g,h=h,
                                  cuts=records,cut_drift=shift,gaussian=ell,leading=first,
                                  beyond_gaussian=diff,remainder=diff-first))
    return dict(**provenance((*SOURCES,"scaleup_dyn_fourier"),files),numpy=np.__version__,
                scipy=scipy.__version__,passed=True,cases=cases,
                scope="Continuous imaginary time. Oscillator displacement before Fock projection. "
                      "Only the Fourier recovery, not the oscillator projection, has Gaussian tails.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,default=DEFAULT)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
