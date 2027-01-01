"""Numerical, non-rigorous size survey at the turning tricritical point.

Use the original spin spectra, without the sextic or any small-field
approximation. Resolve the static transfer eigenvalues by a moment pencil,
and compare zero-mode, free-bridge and dressed-bridge quadratures.
"""
import argparse
import json
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
from scipy.special import logsumexp,zeta
from scipy.fft import dct
from numpy.polynomial.legendre import leggauss

from ft_tc_crossing_spectrum import (
    NAMES,G,TC,DELTA,THERMAL,MODES,ORDER,PANELS,NB,BETA0,BETA1,
    metadata,now,sha,load,require,fields,betas,
)

PILOT=(*NAMES,"crossing_pilot")
Y0=1.0280153046131124
MC=1/(16*G*G)


def save(file,data):
    with file.open("x",encoding="ascii",newline="\n") as out:
        json.dump({**data,"end":now()},out,indent=1,allow_nan=False)
        out.write("\n")


def spectrum(folder,largest=12):
    table={}
    payload={}
    for n in range(3,largest+1):
        p=folder/("spin"+str(n))
        record,data=load(p)
        e=data["energies"]
        require(record["n"]==n and np.max(abs(data["h"]-fields()))<2e-15 and
                np.max(abs(data["beta"]-betas()))<1e-14 and
                e.shape==(len(fields()),2**n) and np.all(np.diff(e,axis=1)>=0),
                "spectrum grid")
        table[n]=data
        payload[p.name]=sha(p/"record.json")
    return table,payload


def coefficients(samples,axis=0):
    """Cosine interpolant, ascending abscissas on [-1,1]."""
    m=samples.shape[axis]-1
    s=dct(np.flip(samples,axis),type=1,axis=axis)/(1.*m)
    u=np.moveaxis(s,axis,0)
    u[0]*=.5
    u[-1]*=.5
    return s


def panels(samples,h,stride=1):
    h=np.asarray(h)
    require(h.ndim==1 and min(h)>=0 and max(h)<=PANELS*.125 and
            len(samples)==len(fields()) and stride in (1,2,4),"field interpolation")
    idx=np.minimum((8*h).astype(int),PANELS-1)
    knots=ORDER*np.arange(PANELS)[:,None]+np.arange(0,ORDER+1,stride)
    c=coefficients(samples[knots],1)
    powers=np.polynomial.chebyshev.chebvander(16*h-2*idx-1,ORDER//stride)
    return np.einsum("ij,ij...->i...",powers,c[idx])


def thermal(data,beta,stride=1):
    b=2*(beta-BETA0)/(BETA1-BETA0)-1.
    require(abs(b)<=1.000000001,"response domain")
    c=coefficients(data[:,::stride],1)
    return np.polynomial.chebyshev.chebval(b,np.swapaxes(c,0,1))


def exact_origin(beta):
    z=.5*beta*DELTA
    return .2*beta+np.log(np.cosh(z)+np.sqrt(np.sinh(z)**2+np.exp(-.8*beta)))


def log_traces(table,beta):
    return {n:logsumexp(-beta*row["energies"],axis=1) for n,row in table.items()}


def ritz(logs,n,last=12,order=4,tol=1.e-12):
    """Finite-N log pressure from positive spatial transfer moments.

    Return lower/upper pressure analogues and largest Ritz quotients.
    Bounds calculated here are affected by double-precision roundoff.
    """
    require(n>=last and last>=2*order+2,"Hankel indices")
    first=last-2*order+1
    c=logs[last]/last
    p=np.array([np.exp(logs[i]-c*i) for i in range(first,last+1)])
    ix=np.add.outer(np.arange(order),np.arange(order))
    a=p[ix].transpose(2,0,1)
    b=p[ix+1].transpose(2,0,1)
    w,u=np.linalg.eigh(a)
    inv=np.zeros_like(w)
    sel=w>tol*w[:,-1,None]
    inv[sel]=1/np.sqrt(w[sel])
    v=u*inv[:,None,:]
    r=np.linalg.eigvalsh(v.transpose(0,2,1)@b@v)[:,::-1]
    r=np.clip(r,0,1)
    require(r[:,0].min()>.7,"Perron estimate")
    # lambda_1^L <= 1 - sum_{j>=2} r_j^L; allocate all unresolved
    # L-power to the largest Ritz value for the finite-N upper estimate.
    h=np.log1p(-np.sum(r[:,1:]**last,axis=1))/last
    lo=np.log(r[:,0])
    with np.errstate(divide="ignore"):
        z=np.log(np.sum(r[:,1:]**n,axis=1))
    h=np.logaddexp(n*h,z)/n
    lo=np.logaddexp(n*lo,z)/n
    return c+lo,c+h,r


def ratio_two(diff,L):
    """Two leading eigenvalues from log Z_{L-1} - (1-1/L) log Z_L."""
    left=np.zeros_like(diff)
    right=np.ones_like(diff)
    for _ in range(46):
        r=.5*(left+right)
        a=np.log1p(r**(L-1))-(1-1/L)*np.log1p(r**L)
        less=a<diff
        left=np.where(less,r,left)
        right=np.where(less,right,r)
    return .5*(left+right)


def two_correction(rho,n,L):
    return np.log1p(rho**n)/n-np.log1p(rho**L)/L


def response(table,logs,beta,n,L=10,stride=1,extend=True):
    if n<L: L=n
    a=thermal(table[L]["response"],beta,stride)
    if n==L or not extend:
        return a
    diff=logs[L-1]-(1-1/L)*logs[L]
    require(max(diff)<np.log(2)/L,"two-mode spatial fit")
    rho=ratio_two(diff,L)
    weight=-rho*(1-rho**(n-L))*(1+rho**(L-1))/((1-rho)*(1+rho**n))
    b=thermal(table[L-1]["response"],beta,stride)
    return a+weight[:,None]*(b-a)


def fluctuation(data,beta,modes=MODES):
    """Quadratic oscillator, with high-frequency correction."""
    u=2*np.pi/beta
    v=u*np.arange(1,modes+1)
    C=8*G*G
    free=C/(1+v*v)
    q=data[:,:modes]*free
    gap=1-q
    require(np.min(gap)>.1 and np.min(q)>-1e-7,"Matsubara stability")
    # Sum the exactly free tail and expand the interacting remainder.
    # q_j = C(a/nu^4-(a+b)/nu^6+(a+b+c)/nu^8) + O(nu^-10).
    a,b,c=data[:,-3:].T
    u4,u6,u8=(zeta(k,modes+1)/u**k for k in (4,6,8))
    logtail=C*(a*u4-(a+b)*u6+(a+b+c+.5*C*a*a)*u8)
    vartail=C**2*(a*u6-(2*a+b)*u8)
    uncoupled=C*(.5/np.tanh(.5*beta)-1/beta)
    correction=2/beta*((free*q/gap).sum(axis=1)+vartail)
    return -np.log1p(-q).sum(axis=1)+logtail,uncoupled+correction,float(gap.min())


def static(logs,n,L=12,order=4,kind="ritz"):
    if n<=L:
        return logs[n]/n,0.
    if kind=="pair":
        r=ratio_two(logs[L-1]-(1-1/L)*logs[L],L)
        return logs[L]/L+two_correction(r,n,L),0.
    lo,hi,_=ritz(logs,n,L,order)
    return hi if kind=="upper" else lo,float(max(abs(hi-lo)))


def gaussian_grid(cutoff=1.5,k=32):
    x,w=leggauss(k)
    edges=np.r_[np.arange(0,cutoff,.125),cutoff]
    a,b=edges[:-1,None],edges[1:,None]
    return (.5*(a+b+(b-a)*x)).ravel(),(.5*(b-a)*w).ravel()


def integrate(h,w,density,var,n):
    f=w*np.exp(density-density.max())
    f=f/f.sum()
    x=h**2
    a=f@(x+var/n)
    b=f@(x*x+6*x*var/n+3*(var/n)**2)
    return np.array([a*n/(4*G**2),b*n**2/(4*G**2)**2,1-b/(3*a*a)])


def row(table,logs,n,T,L=12,order=4,H=10,k=32,spatial="ritz",stride=1,bstride=1,
        dress=True,modes=16,cutoff=1.5):
    beta=1/T
    h,w=gaussian_grid(cutoff,k)
    ell,v,gap=fluctuation(response(table,logs,beta,n,H,bstride,dress),beta,modes)
    pressure,err=static(logs,n,L,order,spatial)
    f=pressure-pressure[0]-beta*MC*fields()**2
    d=n*panels(f,h,stride)
    a,b=panels(np.stack([ell,v],axis=1),h,stride).T
    bare=8*G*G*(.5/np.tanh(.5*beta)-1/beta)
    result=np.stack([integrate(h,w,d,0,n),integrate(h,w,d,bare,n),
                     integrate(h,w,d+a,b,n)])
    meta=dict(log_spread=n*err,origin=abs(pressure[0]-exact_origin(beta)),
              minimum_gap=gap,boundary=float(np.max(d[-k:]-max(d))))
    return result,meta


def T_of(n,t):
    return TC-THERMAL*t/np.cbrt(n)
