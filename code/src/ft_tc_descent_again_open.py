"""Open-chain thermal increments with three distinct boundary perturbations.

At fixed x the ground term and the excited partition sum are evaluated
separately. The finite-cluster data are diagnostics, not interval bounds.
"""
import argparse
from functools import lru_cache
from pathlib import Path
import os
if __name__=="__main__":
    for name in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS","OMP_NUM_THREADS"):
        os.environ[name]="1"
import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.optimize import brentq

from ft_tc_descent_again_reference import DC,DS,demand,write,provenance,SOURCES
from ft_tc_scaleup_field_gap import Doublet

CODE=(*SOURCES,"descent_again_open","scaleup_field_gap")
TEMPS=(.02,.025,.03,.035,.04,.05,.06,.07,.08,.09,.10,.12)
ENDS=(0.,.15,.25,.4)


@lru_cache(maxsize=10)
def blocks(n):
    """Even and odd reflection parity on the open chain."""
    sites=np.arange(1<<n)
    rev=np.zeros_like(sites)
    for j in range(n):
        rev=2*rev+((sites>>j)&1)
    pop=np.array([i.bit_count() for i in range(len(sites))])
    walls=pop[(sites^(sites>>1))%(1<<(n-1))]
    tip=(sites%2)+(sites>>(n-1))
    size=1+(rev!=sites).astype(int)
    results=[]
    for sign in (1,-1):
        reps=sites[(sites<=rev) if sign==1 else (sites<rev)]
        label=np.full(len(sites),-1)
        label[reps]=np.arange(len(reps))
        label[rev[reps]]=np.arange(len(reps))
        flips=[]
        for i in range(n):
            target=reps^(1<<i)
            active=label[target]>=0
            fac=-.5*np.sqrt(size[reps]/size[target])*np.where(target>rev[target],sign,1)
            flips.append((np.flatnonzero(active),label[target[active]],fac[active]))
        results.append((walls[reps],pop[reps],tip[reps],flips))
    demand(sum(len(x[0]) for x in results)==1<<n,"sector sum")
    return results


def spectrum(n,h,d,bias):
    """Relative energies and relative x derivatives from the diagonal part."""
    levels=[]
    slopes=[]
    for walls,pop,tip,flips in blocks(n):
        diag=.4*walls+d*pop+bias*tip
        matrix=np.diag(diag)
        for i,j,t in flips:
            matrix[i,j]+=h*t
        demand(np.max(abs(matrix-matrix.T))<1e-13,"reflection")
        e,v=eigh(matrix,driver="evd",overwrite_a=True,check_finite=False)
        levels.extend(e)
        slopes.extend((e-(v*v).T@diag)/(2*h*h))
    e,u=np.array(levels),np.array(slopes)
    i=e.argmin()
    demand(abs(u.mean())<1e-12,"trace slope")
    return np.delete(e-e[i],i),np.delete(u-u[i],i)


def heat(z,t):
    e,u=z
    w=np.exp(-e/t)
    return np.array([t*np.log1p(w.sum()),-(w@u)/(1+w.sum())])


def normal(t,d):
    q=np.exp(-d/t)
    a=np.exp(-(.8+d)/t)
    return t*np.log1p(2*a/(1-q+np.sqrt((1-q)**2+4*a)))


def shift(p,t,a,c):
    x,k=p["x"],p["kappa"]
    m=p["P"]/x
    f=x*c-a
    y=a+f/k
    return dict(T=t,dD=a,dDx=c,Fshift=f,dx=f/(k*m),linear=y,scaled=y*np.exp(p["gap"]/t))


def local(chain,p,n,bias,item):
    """Follow the nearby zero by direct diagonalizations, no field interpolant."""
    t,d,x0=item["T"],p["delta"],p["x"]
    def station(x):
        h=np.sqrt(x)
        e,u=chain.pair(h,d)
        a,c=heat(spectrum(n,h,d,bias),t)-heat(spectrum(n-1,h,d,bias),t)
        pressure=-e[0]/chain.n+a-normal(t,d)
        derivative=-u[0]/(2*h*chain.n)+c
        return x*derivative-pressure,pressure
    @lru_cache(None)
    def point(x):
        return station(float(x))
    # A right or left sign at x0 decides the direction, including free-end artifacts.
    f0=point(x0)[0]
    demand(f0*item["Fshift"]>0 and abs(f0-item["Fshift"])<2e-12,"baseline")
    end=x0+np.sign(f0)*max(1e-6,2*abs(item["dx"]))
    l,r=sorted([x0,float(end)])
    demand(point(l)[0]>0>point(r)[0],"bracket")
    x=brentq(lambda a:point(a)[0],l,r,xtol=2e-13)
    f,pressure=point(x)
    demand(abs(f)<3e-12 and abs(pressure-p["P"])>1e-10,"local precision")
    return dict(T=t,L=n,end=bias,bracket=[l,r],x=x,residual=f,increment=pressure-p["P"],
                linear=item["linear"],evaluations=point.cache_info().currsize)


def inspect(d):
    chain=Doublet(18)
    p=chain.at_field(d)
    rows=[]
    checks=[]
    for bias in ENDS:
        prior=spectrum(6,p["h"],d,bias)
        for n in range(7,13):
            current=spectrum(n,p["h"],d,bias)
            values=[]
            for t in TEMPS:
                a,c=heat(current,t)-heat(prior,t)
                values.append(shift(p,t,a-normal(t,d),c))
            rows.append(dict(L=n,end=bias,gap=min(current[0]),values=values))
            prior=current
            if n==12 and bias>0:
                demand(max(v["linear"] for v in values)<0,"end correction")
            if d==float(DC) and (n,bias) in ((8,0.),(11,0.),(11,.25),(11,.4)):
                for v in values:
                    if v["T"] in (.04,.08,.09,.10):
                        checks.append(local(chain,p,n,bias,v))
        print(d,bias,flush=True)
    return dict(d=d,baseline=p,clusters=rows,local=checks)


def run():
    info=provenance(CODE)
    rows=[inspect(float(d)) for d in (DS[0],DC,DS[1])]
    demand(info==provenance(CODE),"source drift")
    return dict(**info,passed=True,numpy=np.__version__,scipy=scipy.__version__,threads=1,
                ground_length=18,temperatures=TEMPS,rows=rows,
                scope="Open-cluster first variation and selected local roots. No global or size bound.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    write(p.parse_args().output,run())
