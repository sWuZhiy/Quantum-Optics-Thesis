"""Pressure and field tests at the low-field crossover, with finite spin rings only."""
import argparse
import os
if __name__ == "__main__":
    for key in ("MKL_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"
import numpy as np
import scipy
from pathlib import Path
from ft_tc_return_mechanism_ring import Spectrum, trace, MODULES, provenance, write
from ft_tc_scaleup_field_activation import excitations
from ft_tc_scaleup_field_rings import levels,demand

CODE=(*MODULES,"scaleup_field_activation","descent_gap_survey")
TEMPS=np.arange(16,121)*.0025
FIELDS=(.125,.145,.1476,.1477,.148,.15,.16,.175,.38)


def census(s):
    de,u,w=excitations(s.n,np.sqrt(s.x0),s.d)
    i=de.argmin()
    require_first=abs(u[i]-min(u))<1e-8
    e,l=levels(s.n,s.d,0)
    e-=e.min()
    g0=min(e[e>0])
    upper=l[e>0]@np.exp(-(e[e>0]-de[i])/.12)
    return dict(gap=de[i],gap_x=u[i],normal_gap=g0,minimum=min(u),is_lowest=bool(require_first),
                negative=int(w[u<0].sum()),normal_scaled=upper)


def compete(s,t):
    a,b,_=map(s.poly,trace(s.table,t))
    r=s.r0+a
    roots=r.deriv().roots()
    xp=np.real(roots[np.abs(roots.imag)<1e-9])
    x=np.r_[0.,xp[(xp>0)&(xp<s.edge)],s.edge]
    v=r(x)
    j=np.argmax(v)
    h,m=x[j],v[j]
    demand(m>1/(4*np.sqrt(s.edge)) and j!=len(x)-1,"outer slope or endpoint")
    return dict(T=t,x=h,M=m,H=h*m-s.p0,Q=h*t*b(h),count=len(x)-2,
                endpoint_margin=m-v[-1])


def inspect(n,d,num):
    s=Spectrum(n,d,1.5,num)
    data=census(s)
    grid=[compete(s,t) for t in TEMPS]
    best=max(grid,key=lambda z:z["Q"])
    v=s.peak("Q",best["T"],.005)
    dct=max(s.check(t) for t in (.04,.105,v["T"],.26))
    require_count=max(z["count"] for z in grid)
    demand(dct<1e-10 and v["H"]<0 and v["Q"]>0,"trace check and latent sign")
    if d<=.16:
        demand(max(z["x"] for z in grid)<s.x0 and max(z["H"] for z in grid)<0,"field motion")
    if d<=.16:
        demand(data["is_lowest"] and data["normal_scaled"]<1,"spectral minimum and normal tail")
    return dict(n=n,d=d,order=num,x0=s.x0,P0=s.p0,levels=data,trace_defect=dct,
                Qpeak=v,rows=grid,max_roots=require_count)


def run():
    info=provenance(CODE)
    rows=[]
    for n in (10,12):
        for d in FIELDS:
            for m in ([42,52] if n==10 else [42]):
                y=inspect(n,d,m)
                print(n,d,m,y['levels'],y['Qpeak']['T'],flush=True)
                if m==52:
                    previous=rows[-1]
                    diff=[max(abs(u[key]-v[key]) for u,v in zip(y["rows"],previous["rows"],strict=True))
                          for key in ("x","H","Q")]
                    demand(max(diff)<1e-7,"field resolution")
                    y["difference"]=diff
                rows.append(y)
    demand(info==provenance(CODE),"source drift")
    return dict(**info,passed=True,rows=rows,numpy=np.__version__,scipy=scipy.__version__,threads=1,
                scope="All stationary points of the interpolant at sampled temperatures. "
                      "No enclosure between grid points or infinite chain claim.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
