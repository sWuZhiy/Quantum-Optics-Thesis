"""Hermite perturbations of the instantaneous quantum quadrature at fixed centroid.

The expansion includes the full cubic response at N^-1/2 and both the
quartic and the squared cubic response at N^-1. No uniform remainder bound.
"""
import argparse
import os
from pathlib import Path

if __name__ == "__main__":
    for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from scipy.special import ndtr, eval_hermitenorm, logsumexp, roots_legendre
from scipy.optimize import brentq
from ft_tc_deep_light12_safe import safe_spectrum
from ft_tc_scaleup_dyn_wick import (eigenblocks, kernels, gaussian, contractions, extrapolate)
from ft_tc_return_size_modes import (BOUND, CODE, DELTA, GATE, demand, provenance, verified,
                                    ring_states, spectral_table, fluctuation, write)

MODULES = (*CODE,"scaleup_dyn_wick","deep_light12_safe","descent_bias")
LABELS = ("A","B2","B3","B4","B6")


def hermite(kern,length,beta,cov):
    """Coefficients of E[:exp(lambda z0/sigma): * (D3,D4+D3^2/2)].

    D3,D4 denote the connected cubic and quartic polynomials in the
    fluctuating transverse field. cov holds the eigenvalues of its covariance.
    """
    f2,f3,f4 = kern
    m = len(f2)
    step = beta/m
    c = np.fft.ifft(cov).real
    demand(c[0]>0 and abs(c.sum())<1e-10,"nonzero bridge")
    w = c/np.sqrt(c[0])
    a4,a33 = contractions(kern,length,beta,cov)
    q = np.arange(m)
    ind = (q[:,None]-q[None,:])%m
    # Cubic tensor against one, two and three source shifts.
    response = sum(w[i]*f3[np.ix_(r,r)] for i,r in enumerate(ind.T))
    vec = response@w
    k3 = -step**3/(6*length)
    b3 = k3*(w@vec)
    mat = c[ind]@response
    b2 = 9*k3**2*np.einsum("ij,ji->",mat,mat)
    b4 = 4.5*k3**2*(vec@c[ind]@vec)
    # Quartic tensor. The first time is singled out and summed over all shifts.
    shift = w[ind].T
    pairs = shift@shift.T
    pair0 = shift*w
    u2 = u4 = 0.
    for k in range(m):
        j,l = np.ogrid[:k+1,k:m]
        mult = np.where(j==l,1,np.where((j==k)|(k==l),3,6))
        val = mult*(f4[k]-f2[j]*f2[l-k]-f2[k]*f2[l-j]-f2[l]*f2[k-j])
        both = (c[j]*pairs[k,l]+c[k]*pairs[j,l]+c[l]*pairs[j,k]
                +c[l-k]*pairs[0,j]+c[l-j]*pairs[0,k]+c[k-j]*pairs[0,l])
        allfour = (pair0[:k+1]*shift[k])@shift[k:].T
        u2 += np.sum(val*both)
        u4 += np.sum(val*allfour)
    k4 = step**4/(24*length)
    return np.array([a4+a33,b2+k4*u2,b3,b4+k4*u4,b3*b3/2])


def coeffs(blocks,length,beta,g,slices):
    k = kernels(blocks,beta,slices)
    _,cov,_ = gaussian(k[0],length,beta,g)
    return hermite(k,length,beta,cov)


def tails(x,values,n):
    """Unnormalized upper tail in standard deviations, up to order 1/N."""
    a,b2,b3,b4,b6 = values
    correction = (b3*eval_hermitenorm(2,x)/np.sqrt(n)+
                  (b2*x+b4*eval_hermitenorm(3,x)+b6*eval_hermitenorm(5,x))/n)
    return (1+a/n)*ndtr(-x)+np.exp(-x*x/2)*correction/np.sqrt(2*np.pi)


def both(y,sd,cut,values,n):
    # At negative threshold H_3 changes sign in the reflected tail.
    rev = (values[0],values[1],-values[2],values[3],values[4])
    return tails((cut-y)/sd,values,n)+tails((cut+y)/sd,rev,n)


def crystal(length,delta,t,g,h,levels):
    """Exact static weight and continuous Gaussian modes, discrete Wick coefficients."""
    blocks = eigenblocks(length,delta,h)
    logz = logsumexp(np.concatenate([np.log(m)-v/t for m,v,_ in blocks]))
    table = spectral_table(ring_states(length,delta,h),length,1/t)
    cut = max(64,int(np.sqrt(2*np.max(table[0]))/(2*np.pi*t))+1)
    ell,var = fluctuation(table,t,g,cut)
    raw = np.array([coeffs(blocks,length,1/t,g,m) for m in levels])
    return logz+ell-length*(h/(4*g))**2/t,var,raw


def fock(n,d,t,g,cut):
    """Direct quadrature integral of a Fock-truncated equilibrium state."""
    s = safe_spectrum(n,d,g,cut,verbose=False)
    rho = s.trace(s.probabilities(t))
    def above(a):
        # Integrate a finite Hermite series over the central interval.
        x,u = roots_legendre(64)
        scale = a*np.sqrt(2*n)
        x *= scale
        basis = np.zeros((cut,len(x)))
        basis[0] = np.pi**(-.25)*np.exp(-x*x/2)
        basis[1] = np.sqrt(2)*x*basis[0]
        for k in range(2,cut):
            basis[k] = (np.sqrt(2)*x*basis[k-1]-np.sqrt(k-1)*basis[k-2])/np.sqrt(k)
        return 1-scale*(u@np.sum(basis*(rho@basis),axis=0))
    mass = above(GATE)
    amp = brentq(lambda a:above(a)-mass/2,GATE,.7,xtol=5e-15)
    return dict(levels=cut,median=amp**2,mass=mass,virial=s.virial_error,
                last_two=float(np.diag(rho)[-2:].sum()))


def integrate(n,d,t,g,nodes,end,levels):
    grid,weights = roots_legendre(nodes)
    h = end*(grid+1)/2
    y = h/(4*g)
    logz,var,raw = zip(*(crystal(n,d,t,g,v,levels) for v in h))
    u = np.log(weights)+logz
    p = np.exp(u-u.max())
    sd = np.sqrt(np.array(var)/n)
    raw = np.array(raw).transpose(1,2,0)
    def solve(b):
        def above(cut):
            return p@both(y,sd,cut,b,n)/(p@(1+b[0]/n))
        mass = above(GATE)
        demand(0<mass<=1,"conditional probability")
        amp = brentq(lambda a:above(a)-mass/2,GATE,.7,xtol=5e-15)
        return dict(median=amp**2,mass=mass)
    result = solve(np.zeros_like(raw[0]))
    rich = extrapolate(*raw[-3:])
    return dict(nodes=nodes,end=end,gaussian=result,
                coarse=solve(extrapolate(*raw[:3])),corrected=solve(rich))


def small(n,d,t,g):
    refs = [fock(n,d,t,g,k) for k in (20,28)]
    cut = abs(refs[-1]["median"]-refs[0]["median"])
    demand(cut<1e-6,"Fock cutoff")
    grids = (8,16,32,64)
    trials = [integrate(n,d,t,g,order,end,grids) for order,end in
              [(24,3.2),(40,4.)]]
    final = trials[-1]
    order_change = abs(final["corrected"]["median"]-trials[0]["corrected"]["median"])
    return dict(n=n,delta=d,T=t,g=g,grids=grids,fock=refs,profiles=trials,cut=cut,
                refinement=order_change,
                time=abs(final["coarse"]["median"]-final["corrected"]["median"]),
                gaussian=final["gaussian"]["median"]-refs[-1]["median"],
                corrected=final["corrected"]["median"]-refs[-1]["median"])


def run():
    doc = verified(BOUND.with_name("modes.json"))
    demand(doc["passed"],"reference")
    rows,pairs = [],[]
    base = [k for k in doc["records"] if k["L"]==12 and k["order"]==40]
    demand(len(base)==2,"both temperatures")
    for r in base:
        for n in (3,4,6,8):
            item = small(n,DELTA,r["T"],r["g"])
            print(n,r["T"],item["gaussian"],item["corrected"],item["refinement"],
                  item["time"],flush=True)
            rows.append(item)
        for a,b in ((-4,-2),(-3,-1)):
            pair = {k:2*rows[b][k]-rows[a][k] for k in ("gaussian","corrected")}
            pairs.append(dict(n=rows[a]["n"],T=r["T"],**pair))
    demand(max(v["refinement"] for v in rows)<1e-6,"field quadrature")
    return dict(**provenance(MODULES,[BOUND.with_name("modes.json")]),
                numpy=np.__version__,scipy=scipy.__version__,passed=True,threads=1,
                rows=rows,pairs=pairs,gate=GATE,
                scope="Direct quadrature check on small finite rings, not a large-N bound.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
