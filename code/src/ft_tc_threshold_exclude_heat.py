"""Bound all cold latent heats using pressures on a slightly warmer isotherm."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import os
if __name__=="__main__":
    for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[k]="1"

import numpy as np
import scipy
from ft_tc_threshold_exclude_rect import (CODE as RECT,D,END,Data,provenance,write,demand,
    LIMIT,corners,support,exact)
from ft_tc_threshold_exclude_grid import normal,STEP
from ft_tc_descent_again_probe import (I,S,ip,fmt,exp_coeff,power,lower_polynomial,
    fit,roots,positive)
from ft_tc_descent_again_heat import positive_line
from ft_tc_threshold_exclude_ten import CODE as TEN

CODE=tuple(dict.fromkeys((*RECT,*TEN,"descent_again_heat","threshold_exclude_heat")))
START=F(".103")
STEP_T=F(".0026")
RATIO=F("1.04")
TARGET=F(".0031")
PAD=F(".00042")
PRICE=F(".00004")


def normal_bound(b,d0,d1):
    """Interval normal pressure and T*s. For cold bounds only."""
    d=I(ip(d0).lo,ip(d1).hi)
    beta=ip(b)
    a=d+ip(F(".8"))
    w=(-a*beta).exp()
    v=(-beta*d).exp()
    disc=((1-v)*(1-v)+4*w).sqrt()
    u=2*w/(1-v+disc)
    demand(0<=u.lo<=u.hi<S,"log series")
    # Alternating series bounds through cubic.
    p=(u-u*u/2+I(0,(power(u,3)/3).hi))/beta
    der=-(a*w+d*v*u)/((1-v+2*u)*(1+u))
    ts=p-der
    demand(ts.lo>=0,"normal entropy")
    return p,ts


def cap(pt,m,c):
    demand(pt.edge==1 and 16*m**2>1 and c>0,"linear bound")
    shifted=[[v*ip(-n*pt.b*c).exp() for v in row] for n,row in enumerate(pt.lines,1)]
    # The off-axis spectral zero suppresses the largest subleading eigenvalue.
    poly=lower_polynomial(shifted,[3900000],ip(m*pt.b))
    return positive_line(poly,F(1))


def early(data):
    upper=normal_bound(1/START,D[0],D[-1])[0]
    demand(F(upper.hi,S)<PRICE*LIMIT**2,"zero-temperature trial")
    next_b=F(8)
    rows=[]
    bounds=[]
    for i,s in enumerate(data.slopes):
        pt=data.at(2*i,next_b)
        test=cap(pt,s-PRICE,PAD)
        hi=(F(pt.normal.hi,S)+PAD)*START/(1/next_b-START)
        bounds.append(hi)
        rows.append(dict(d=str(pt.d),**test,limit=str(hi)))
    demand(max(bounds)<TARGET,"early bound")
    return dict(checks=rows,cold=str(START),next=str(1/next_b),price=str(PRICE),pad=str(PAD),
                Q=str(max(bounds)))


def lower_guess(center):
    return F(round(float(np.interp(float(center.b),[7.5,8,8.5,9,9.5,10],
                    [.3942,.404,.4108,.4156,.4191,.4216]))*10**6),10**6)


def box(data,j,a,b,target=TARGET):
    # a and b are physical temperatures. All pressures are ground-shifted.
    pts,mid=corners(data,j,1/b,1/a)
    s=lower_guess(mid)
    vals,trials=support(pts,mid,s)
    _,lower=normal_bound(1/a,D[2*j],D[2*j+2])
    _,upper=normal_bound(1/b,D[2*j],D[2*j+2])
    demand(F(upper.hi,S)<target,"negative heat")
    out=[]
    for pt,(m,chord) in zip(pts,vals,strict=True):
        more=data.at(pt.i,pt.b/RATIO)
        diff=F((more.normal-pt.normal).hi,S)+chord
        allowance=(RATIO-1)*(target+F(lower.lo,S))-diff
        c=F(allowance*10**11//1-1,10**11)
        demand(c>0,"entropy allowance")
        bound=(diff+c)/(RATIO-1)-F(lower.lo,S)
        demand(bound<target,"signed Q")
        out.append(dict(m=str(m),price=str(c),chord=str(chord),**cap(more,m,c)))
    return dict(T=[str(a),str(b)],s=str(s),checks=out,trials=trials,
                normal_Ts=[fmt(lower.lo),fmt(upper.hi)])


def run(folder):
    data=Data(folder)
    info=provenance(CODE,data.files)
    zero=early(data)
    def visit(j,a,b,depth=0):
        try:
            return [box(data,j,a,b)]
        except ArithmeticError as err:
            if depth>=4:
                raise ArithmeticError((j,a,b,err)) from err
            t=(a+b)/2
            return visit(j,a,t,depth+1)+visit(j,t,b,depth+1)
    bands=[[] for _ in D[1::2]]
    t=START
    while t<1/END:
        right=min(1/END,t+STEP_T)
        for j,band in enumerate(bands):
            rows=visit(j,t,right)
            a=t
            for row in rows:
                l,h=map(F,row["T"])
                demand(a==l<h,"cold interval")
                a=h
            demand(a==right,"seam")
            band.extend(rows)
        t=right
        print(float(t),list(map(len,bands)),flush=True)
    demand(info==provenance(CODE,data.files),"source drift")
    return dict(**info,passed=True,delta=list(map(str,D[::2])),zero=zero,T_max=str(1/END),
                ratio=str(RATIO),upper=str(TARGET),bands=bands,numpy=np.__version__,
                scipy=scipy.__version__,threads=1,
                scope="Absolute Q at all global choices of field on the stated cold interval.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    dest=ap.parse_args().output
    write(dest,run(dest.resolve().parent))
