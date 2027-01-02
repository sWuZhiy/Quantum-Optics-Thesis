"""Global T=0 support on an extended longitudinal interval."""
import argparse
from fractions import Fraction as F
import os
from pathlib import Path
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"
import numpy as np
import scipy
from ft_tc_threshold_exclude_grid import (CODE as GRID,D,demand,write,provenance)
from ft_tc_descent_again_zero import exclude
from ft_tc_descent_again_reference import SOURCES,Orbit

CODE=tuple(dict.fromkeys((*GRID,*SOURCES,"threshold_exclude_floor")))
LOW=F(".4")
LIMIT=F(".645")
TRIAL=F(".654")
SUPPORT=F(".2709")
SAFETY=F(".0000028")
UNIT=10**11


def weight(r,u,d,h):
    q=r.energy(r.propose(d,h),d,h)
    v=u.ray(u.propose(d,h),d,h)
    return F(((q-v)/h**2-SAFETY)*UNIT//1,UNIT)


def grid():
    values=[LIMIT]
    while values[-1]>LOW:
        values.append(max(LOW,F(round((TRIAL-(TRIAL-values[-1])*F("1.34"))*10**6),10**6)))
    return values


def run():
    info=provenance(CODE)
    demand(LOW<LIMIT<TRIAL and SUPPORT>1/(4*(D[0]+F(".8"))),"zero response")
    root=exclude(9,D[0],SUPPORT,LOW**2)
    m,n=13,14
    ring=Orbit(m)
    high=Orbit(n)
    ds=D[::2]
    slopes=[weight(ring,high,d,TRIAL) for d in ds]
    print(list(map(float,slopes)),flush=True)
    demand(min(slopes)>SUPPORT,"support floor")
    line=grid()
    margin=[]
    for d,s in zip(ds,slopes,strict=True):
        raw=[ring.energy(ring.propose(d,h),d,h) for h in line]
        vals=[u/m+s*h*h for u,h in zip(raw,line,strict=True)]
        chord=[min(x,y)-s*(h-l)**2/4 for x,y,h,l in zip(vals,vals[1:],line,line[1:])]
        demand(min(chord)>0,"chord "+str((d,float(min(chord)))))
        margin.append(dict(d=str(d),energies=list(map(str,raw)),gaps=list(map(str,chord))))
    panels=[]
    for a,b,r,s in zip(ds,ds[1:],slopes,slopes[1:]):
        rows=[]
        for k in range(8):
            x=a+(b-a)*k/8
            y=x+(b-a)/8
            v=high.propose((x+y)/2,TRIAL)
            checks=[]
            for d in (x,y):
                target=r+(s-r)*(d-a)/(b-a)
                lower=ring.energy(ring.propose(d,TRIAL),d,TRIAL)
                upper=high.ray(v,d,TRIAL)
                gap=lower-upper-target*TRIAL**2
                demand(gap>0,"nonlinear support "+str((d,float(gap))))
                checks.append([str(d),str(lower),str(upper),str(gap)])
            rows.append(checks)
        panels.append(rows)
        print(float(b),flush=True)
    floor=F(min(slopes)*LIMIT**2*10**10//1,10**10)
    demand(floor>F(".112") and info==provenance(CODE),"source drift or weak pressure floor")
    return dict(**info,passed=True,delta=list(map(str,ds)),slopes=list(map(str,slopes)),
                trial=str(TRIAL),limit=str(LIMIT),P0=str(floor),zero=root,low=str(LOW),
                support=str(SUPPORT),grid=list(map(str,line)),checks=margin,panels=panels,
                numpy=np.__version__,scipy=scipy.__version__,threads=1,
                scope="Piecewise affine lower M(0,d), uniform optical lower bound.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
