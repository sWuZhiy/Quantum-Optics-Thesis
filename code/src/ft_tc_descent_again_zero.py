"""Zero-temperature optical reference on a short longitudinal interval.

Periodic traces bracket the infinite-chain pressure. Floating vectors
only propose rational Rayleigh quotients. No finite-ring extrapolation.
"""
import argparse
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import os
if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"
import numpy as np
import scipy
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

from ft_tc_global_report import ROOT, write
from ft_tc_return_ice import CODE, no_root, basis, count, determinant, demand, provenance

MODULES = (*CODE,"descent_again_zero")
BASE = ROOT/"results/runs/2027-01-02-ft-tc-descent/again"
DC, WIDTH = F(".147693"), F(".000003")
SLOPE, EDGE = F(".27275"), F(".410")
H = F(".654")
REF = EDGE*SLOPE


def trial(n,d,h):
    """Use a positive starting vector and verify the resulting ray exactly."""
    sites = np.arange(1<<n)
    pop = np.array([i.bit_count() for i in range(1<<n)])
    diff = pop[sites ^ ((2*sites)%(1<<n) + (sites>>(n-1)))]
    row = np.tile(sites,n+1)
    col = np.concatenate([sites] + [sites^(1<<j) for j in range(n)])
    vals = np.r_[.4*diff+float(d)*pop, np.full(n*(1<<n),-float(h)/2)]
    mat = coo_matrix((vals,(row,col))).tocsr()
    _,vec = eigsh(mat,k=1,which="SA",v0=np.ones(len(sites)),tol=1e-14)
    v = [round(float(z)*10**14) for z in vec[:,0]]
    norm = sum(x*x for x in v)
    demand(norm>0,"ray")
    mag = sum(x*x*i.bit_count() for i,x in enumerate(v))
    bond = sum(x*x*(i^(((i<<1)%(1<<n))+(i>>(n-1)))).bit_count() for i,x in enumerate(v))
    off = sum(x*v[i^(1<<j)] for i,x in enumerate(v) for j in range(n))
    return v,(F(2,5)*bond-h*off/2)/norm,F(mag,norm)


def exclude(n,d,s,cut):
    """E_n(d,x)>-nsx for every 0<x<=cut, by exact inertia and a root test."""
    slope = -n*s
    demand(count(n,d,cut/2,slope*cut/2,True)==0,"inertia")
    den = lcm(10,d.denominator,slope.denominator)
    return no_root(len(basis(n,True)),F(0),cut,lambda x:
                   determinant(n,d,x,slope*x,den,True,False))


def run():
    info = provenance(MODULES)
    v,a,b = trial(11,DC,H)
    ds = [DC-WIDTH,DC+WIDTH]
    thresholds = []
    for d in ds:
        price = a+d*b+H*H*SLOPE
        e = F((price*10**12//1)+1,10**12)
        demand(count(10,d,H*H,e,True)==0,"trial lower bound")
        thresholds.append(str(e))
    demand(SLOPE>1/(4*(ds[0]+F(".8"))) and H*H>EDGE,"zero exclusion")
    root = exclude(9,ds[0],SLOPE,EDGE)
    demand(info==provenance(MODULES),"source drift")
    return dict(**info,passed=True,range_d=list(map(str,ds)),h=str(H),vector=v,
                energy10=thresholds,root9=root,edge=str(EDGE),m=str(SLOPE),P0_lower=str(REF),
                numpy=np.__version__,scipy=scipy.__version__,threads=1,
                scope="All zero-temperature infinite-chain maximizers, lower bound only.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    write(parser.parse_args().output,run())
