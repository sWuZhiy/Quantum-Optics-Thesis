"""Continuous nonzero modes compared with the Gaussian profiles, with tails."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from scipy.fft import dct,idct
from ft_tc_descent_bias_profiles import unpack
from ft_tc_descent_check_modes import (FILES,MODULES,LIMIT,LENGTH,NODES,CHIMAX,
                                       verified,demand,provenance,write,eigenblocks)
TERMS = 32
MODES = 128


def dispersion(length,d,t,h,number):
    """All positive nonzero frequencies up to number."""
    blocks = eigenblocks(length,d,h)
    nu = np.arange(1,number+1)*(2*np.pi*t)
    start = min(e[0] for _,e,_ in blocks)
    z = sum(mult*np.exp(-(e-start)/t).sum() for mult,e,v in blocks)
    chi = np.zeros(len(nu))
    for mult,e,v in blocks:
        p = mult*np.exp(-(e-start)/t)/z
        a,b = np.triu_indices(len(e),k=1)
        gap = e[b]-e[a]
        weights = (2/length)*v[a,b]**2*(p[a]-p[b])*gap
        chi += weights@(1/(gap[:,None]**2+nu**2))
    return chi


def series(d,t,g,coeff,n=NODES,k=MODES,p=TERMS):
    beta = 1/t
    h = LIMIT/2*(1+np.cos(np.pi*(np.arange(n)+.5)/n))
    chi = np.array([dispersion(LENGTH,d,t,x,k) for x in h])
    rho = np.exp(np.arcsinh(2*.034/LIMIT))
    den = 1-.5*(beta*.034*LENGTH/2)**2
    err = 4*beta/LENGTH*(LENGTH/2)**2/den*rho**(1-n)/(rho-1)
    # Use > p*(n-1) nodes. All residuals below are finite polynomials.
    m = p*n
    x = LIMIT/2*(1+np.cos(np.pi*(np.arange(m)+.5)/m))
    approx = idct(dct(chi,type=2,axis=0),n=m,type=2,axis=0)*(m/n)
    free = 1/(1+(2*np.pi*t*np.arange(1,k+1))**2)
    u = 8*g*g*free*approx
    q = 8*g*g*free*(CHIMAX+err)
    demand(np.all(abs(u)<q) and max(q)<1,"geometric expansion")
    ell,v = [f(x*x) for f in coeff[:2]]
    z = u.copy()
    l = ell.copy()
    r = v-.25/np.tanh(.5*beta)+.5*t
    for j in range(1,p+1):
        l -= z.sum(axis=1)/j
        r -= t*(z@free)
        z *= u
    def norm(a):
        coeff = dct(a,type=2)/len(a)
        return abs(coeff[0])/2+np.sum(abs(coeff[1:]))
    # Positive-frequency tails. The double commutator bound is d/2+.8.
    b = 8*g*g*(d/2+.8)/(2*np.pi*t)**4
    rem = b/k**4
    demand(rem<1,"tail")
    tail_ell = b/((1-rem)*3*k**3)
    tail_v = t*b/((1-rem)*(2*np.pi*t)**2*5*k**5)
    uerr = 8*g*g*free*err
    ell_err = np.sum((q**(p+1)/(p+1)+uerr)/(1-q))
    v_err = t*np.sum(free*(q**(p+1)+uerr/(1-q))/(1-q))
    return dict(chi_error=err,log_coeff=norm(l),variance_coeff=norm(r),
                log_finite=ell_err,variance_finite=v_err,log_tail=tail_ell,
                variance_tail=tail_v,log_bound=tail_ell+ell_err+norm(l),
                variance_bound=tail_v+v_err+norm(r),v_min=.25/np.tanh(.5*beta)-.5*t)


def run():
    rows = [v for f in FILES for v in verified(f)["records"] if v["L"]==12]
    rec = []
    for row in rows:
        d,t,g = row["delta"],row["T"],row["g"]
        val = series(d,t,g,unpack(row)[1])
        demand(val["log_bound"]<2e-6 and val["variance_bound"]<1e-7,"Gaussian fit")
        print(d,t,val["log_bound"],val["variance_bound"],flush=True)
        rec.append(dict(delta=d,T=t,g=g,**val))
    return dict(**provenance((*MODULES,"descent_check_gauss"),FILES),passed=True,threads=1,
                numpy=np.__version__,scipy=scipy.__version__,L=LENGTH,limit=LIMIT,
                nodes=NODES,terms=TERMS,modes=MODES,chi_bound=CHIMAX,records=rec,
                scope="Continuous Matsubara response and finite polynomial comparison, "
                "with mode and series tails. Floating coefficients.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
