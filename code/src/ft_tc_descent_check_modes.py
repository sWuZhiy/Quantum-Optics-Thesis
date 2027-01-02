"""Continuous-time cubic moment on a finite auxiliary spin ring.

Exact nonzero Matsubara frequency response and explicit high-frequency tail.
All numerical evaluations still use double precision.
"""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from scipy.fft import dct
from ft_tc_scaleup_dyn_wick import contractions
from ft_tc_descent_check import (CODE,OUTPUT,provenance,write,demand,verified,
                                 eigenblocks,kernels,gaussian)

MODULES = (*CODE,"descent_check_modes")
FILES = [OUTPUT/(k+".json") for k in ("profiles","late")]
LENGTH = 8
LIMIT = .32
CHIMAX = .31
CUT = 24
NODES = 196


def triples(beta,blocks,kmax,length):
    """Fourier matrix elements at a,b,-a-b, with a,b>0, and susceptibility.

    The array tri includes unused entries a+b>kmax (always masked by caller).
    """
    idx = np.arange(1,kmax+1)
    nu = idx*(2*np.pi/beta)
    start = min(e[0] for _,e,_ in blocks)
    part = sum(mult*np.exp(-beta*(e-start)).sum() for mult,e,v in blocks)
    chi = np.zeros(kmax)
    same = np.zeros((kmax,kmax))
    opposite = np.zeros_like(same)
    for mult,e,op in blocks:
        v = (op+op.T)/2
        p = mult*np.exp(-beta*(e-start))/part
        x = v/(e[None,None,:]-e[None,:,None]-1j*nu[:,None,None])
        chi += (2/length)*np.sum(x.real*(p[:,None]*v),axis=(1,2))
        left = ((x@v)*p[None,:,None]).reshape(kmax,-1)
        real = left.real@x.real.reshape(kmax,-1).T
        imag = left.imag@x.imag.reshape(kmax,-1).T
        same += real+imag
        opposite += real-imag
    a = idx[:,None]-1
    b = idx[None,:]-1
    c = (a+b+1)%kmax
    tri = (2/beta**2)*(same[a,b]+opposite[a,c]+opposite[b,c])
    return chi,tri


def cubic(tri,beta,length,eig):
    """Six choices of placement and sign of the largest frequency."""
    i = np.arange(len(eig))
    k = i[:,None]+i[None,:]+1
    lam = np.append(eig,0.)
    terms = tri**2*eig[:,None]*eig[None,:]*lam[np.minimum(k,len(eig))]
    return float(beta**6/(2*length**2)*terms.sum())


def upper_cov(beta,g,idx,chi=CHIMAX):
    demand(np.all(8*g*g*chi<1),"domination by free bridge")
    nu = idx*(2*np.pi/beta)
    return 8*g*g/(beta*(1+nu**2-8*g*g*chi))


def high(beta,g,length,d,kmax):
    """Both signs and all placements, including repeated frequencies."""
    unit = 8*g*g*beta/(4*np.pi**2)
    bound = length*(d/2+.8)*beta/(4*np.pi**2)
    # k>K largest, j>=k/2 next, l=k-j>=1. Twelve choices of labels/signs.
    return beta**6/length**2*unit**3*bound**2*(length/2)**2*16*(np.pi**2/6)/(7*kmax**7)


def response(d,t,g,h,length=LENGTH,kmax=CUT):
    beta = 1/t
    blocks = eigenblocks(length,d,h)
    chi,tri = triples(beta,blocks,kmax,length)
    idx = np.arange(1,kmax+1)
    bound = upper_cov(beta,g,idx)
    real = upper_cov(beta,g,idx,chi)
    return np.array([chi[0],cubic(tri,beta,length,bound),cubic(tri,beta,length,real)])


def envelope(values,bound,rho):
    """Chebyshev-Gauss interpolation error and a coefficient absolute sum."""
    n = len(values)
    coef = dct(values,type=2)/n
    coef[0] /= 2
    return dict(sample=float(values.max()),coeff=float(coef[0]+abs(coef[1:]).sum()),
                error=float(4*bound*rho**(1-n)/(rho-1)))


def check(d,t,g,spot):
    beta = 1/t
    out = []
    for h in (spot,LIMIT):
        blocks = eigenblocks(LENGTH,d,h)
        vals = []
        for m in (32,64,128):
            ker = kernels(blocks,beta,m)
            ell,c,_ = gaussian(ker[0],LENGTH,beta,g)
            vals.append(contractions(ker,LENGTH,beta,c)[1])
        rich = (vals[0]-20*vals[1]+64*vals[2])/45
        result = response(d,t,g,h,kmax=40)
        out.append(dict(h=h,cut=40,partial=result[2],discrete=vals,rich=rich,
                        error=abs(rich-result[2])))
    return out


def runone(d,t,g,spot):
    l = LENGTH
    beta = 1/t
    h = .5*LIMIT*(1+np.cos(np.pi*(np.arange(NODES)+.5)/NODES))
    resp = np.array([response(d,t,g,x) for x in h])
    width = .034
    rho = np.exp(np.arcsinh(2*width/LIMIT))
    den = 1-.5*(beta*width*l/2)**2
    demand(den>0,"zero-free ellipse")
    chi = envelope(resp[:,0],beta/l*(l/2)**2/den,rho)
    demand(chi["coeff"]+chi["error"]<CHIMAX,"chi above ceiling")
    mass = 8*g*g*beta/12
    a33 = envelope(resp[:,1],beta**6/(12*l*l)*(l/2)**6*mass**3/den**2,rho)
    tail = high(beta,g,l,d,CUT)
    a33["tail"] = tail
    a33["total"] = a33["coeff"]+a33["error"]+tail
    vals = check(d,t,g,spot)
    demand(max(r["error"] for r in vals)<2.e-8,"frequency vs time product")
    print(d,t,chi["coeff"],a33["total"],tail,flush=True)
    return dict(delta=d,T=t,g=g,samples=np.column_stack((h,resp)).tolist(),
                width=width,rho=rho,chi=chi,A33=a33,checks=vals)


def run():
    rows = [v for f in FILES for v in verified(f)["records"] if v["L"]==12]
    rec = [runone(r["delta"],r["T"],r["g"],np.sqrt(r["x"])) for r in rows]
    return dict(**provenance(MODULES,FILES),passed=True,threads=1,
                numpy=np.__version__,scipy=scipy.__version__,L=LENGTH,limit=LIMIT,cut=CUT,
                nodes=NODES,chi_bound=CHIMAX,columns=["h","chi1","A33_upper_partial","A33_partial"],
                records=rec,scope="Continuous Matsubara grid on auxiliary spin ring, "
                "analytic tails, floating inputs and Chebyshev coefficients.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
