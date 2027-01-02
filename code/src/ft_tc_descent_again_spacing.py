"""Positive temperature separation using the witness and a refined field cut."""
from fractions import Fraction as F
from pathlib import Path
import argparse
import os
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"
from ft_tc_descent_again_heat import (MODULES,EPS,NEXT,WITNESS,LOWER,X,CASE,COLD,MIN_M,L,
    Point,ip,normal,lower_polynomial,positive_line,load,verified,provenance,write,demand,fmt)
from ft_tc_descent_again_probe import fit,roots,positive,S

SOURCES=(*MODULES,"descent_again_spacing")
CUT=F(".107")
M=F(".272705")
OFFSET=F(".000390")
X2=F(".31")
MU=F(".275944")
PREVIOUS=F(".275574")


def section(point):
    """X..X2 in the central longitudinal field. Reserve EPS/X on the slope."""
    demand(point.edge==1 and 0<X<X2<1,"field range")
    z=WITNESS*(MU-EPS/X)
    eig=fit(point.moments(X2))
    zeros=roots(eig,ip(z*X2).exp().lo/S)
    poly=lower_polynomial(point.lines,zeros,ip(z))
    # y=x/X2, so the ordinary Horner test now covers only [X/X2,1].
    scaled=[int((X2**j*p)//1) for j,p in enumerate(poly)]
    low,count=positive(scaled,X/X2)
    demand(low>0,"optical section")
    return dict(roots=zeros,margin=fmt(low),count=count)


def run(folder):
    data,files=load(folder)
    files.append(folder/"heat.json")
    inputs=provenance(SOURCES,files)
    prior=verified(files[-1])
    w=prior["witness"]
    demand(prior["passed"] and F(w["x_min"])==X and F(w["beta"])==WITNESS
           and F(w["s"])==CASE and F(prior["cold"]["beta"])==COLD,"ancestry")
    demand(F(w["trial"]["lo"])-EPS/CASE>MU,"witness")
    new=section(Point(data,WITNESS))
    lower=Point(data,LOWER).exclude(X2,PREVIOUS)
    pn,s,_=normal(WITNESS)
    q=normal(LOWER)[0]
    Qmin=(pn-q+ip((MU-PREVIOUS)*X2-EPS))*ip(LOWER/(LOWER-WITNESS))-s
    pressure=normal(1/CUT)[0]
    demand((ip((MIN_M-M)*L*L)-pressure).lo>0 and 16*M*M>1,"cold trial")
    p=Point(data,NEXT)
    demand(p.edge==1,"unit interval")
    shifted=[[v*ip(-n*NEXT*OFFSET).exp() for v in row] for n,row in enumerate(p.lines,1)]
    test=positive_line(lower_polynomial(shifted,[3900000],ip(M*NEXT)),F(1))
    demand(1/COLD<CUT<1/NEXT,"temperature order")
    Qmax=(normal(NEXT)[0]+ip(OFFSET+EPS))*ip(NEXT/(1/CUT-NEXT))
    demand(Qmin.lo>Qmax.hi and inputs==provenance(SOURCES,files),"heat gap or drift")
    return dict(**inputs,passed=True,delta=prior["delta"],cold_max=str(CUT),optical=str(1/COLD),
                gap=str(CUT-1/COLD),x=str(X2),price=str(MU),previous=str(PREVIOUS),
                cold_support=str(M),offset=str(OFFSET),extra=new,cold=test,near=lower,
                lower=fmt(Qmin.lo),upper=fmt(Qmax.hi),
                scope="Strict separation of every global optical and signed/absolute heat maximum.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    path=p.parse_args().output
    write(path,run(path.resolve().parent))
