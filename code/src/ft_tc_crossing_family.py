"""Uniform Binder-root certificate for the scalar sextic crossover.

B=b^3, p=b(A-b^2), a=B^(-1/2).  Enclose all a in [0,3/4].
Fixed binary64 operation budget for positive quadrature sums only.
All signs, node validation, parameter tiles and margins use integers.
"""
import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np

from ft_tc_crossing_fredholm import (
    I,S,ONE,ZERO,pt,fmt,upper,lower,mid,demand,exp,SOURCES,
)
from ft_tc_scale_field import provenance
from ft_tc_global_report import write


CODE=(*SOURCES,"crossing_family")
ORDER=24
PANELS=128
PAD=pt(".0000001")
DEN=10**12


def leg(z):
    a,b=ONE,z
    for j in range(2,ORDER+1):
        a,b=b,((2*j-1)*z*b-(j-1)*a)/j
    return b,ORDER*(a-z*b)/(1-z*z)


@lru_cache(None)
def rule():
    """Certified roots and weights. Guesses only come from floating point."""
    seeds=np.polynomial.legendre.leggauss(ORDER)[0]
    x=[]
    w=[]
    last=-S
    unit=pt("1e-38").lo
    for guess in seeds:
        a=max(last+1,round(guess*S)-S//10**11)
        b=round(guess*S)+S//10**11
        left=leg(I(a))[0].sign()
        demand(a>last and left*leg(I(b))[0].sign()==-1,"disjoint Gauss roots")
        while b-a>unit:
            c=(a+b)//2
            test=leg(I(c))[0].sign()
            demand(test,"Legendre sign")
            if left==test:a=c
            else:b=c
        z=I(a,b)
        prime=leg(z)[1]
        weight=2/((1-z*z)*prime*prime)
        demand(weight.lo>0 and weight.hi-weight.lo<pt("1e-23").lo,"weights")
        x.append((z.lo+z.hi)/(2*S))
        w.append((weight.lo+weight.hi)/(2*S))
        last=b
    nodes=((np.arange(PANELS)[:,None]+(1+np.asarray(x))/2)/PANELS).ravel()
    weights=np.tile(np.asarray(w)/(2*PANELS),PANELS)
    demand(len(nodes)==PANELS*ORDER and nodes[0]>1e-6 and nodes[-1]<1,"grid")
    return nodes,weights


def atten(z):
    # No libm error assumption on an exponential. Clipping at 64 is
    # included in the additive quadrature allowance.
    u=np.minimum(z,64.)/1024.
    v=1.
    for j in range(12,0,-1):
        v=1.-u*v/j
    for _ in range(10):
        v=v*v
    return v


def geometry(lo,hi,nodes,weights):
    # x>=0. Split x at 1/2,1. u is distance from the nearer zero divided by a.
    c=10. if hi==0 else min(10.,.5/hi)
    d=10. if lo==0 else min(10.,.5/lo)
    z,w=nodes,weights
    l,r=min(.5,10*lo)*z,min(.5,10*hi)*z
    lower_x=np.concatenate((l,1-r,1+10*lo*z))
    upper_x=np.concatenate((r,1-l,1+10*hi*z))
    l0=np.concatenate((c*z*(1-r*r),c*z*(1-r)*(2-r),10*z*(1+10*lo*z)*(2+10*lo*z)))
    h0=np.concatenate((d*z*(1-l*l),d*z*(1-l)*(2-l),10*z*(1+10*hi*z)*(2+10*hi*z)))
    return ((lower_x*lower_x,l0*l0,np.concatenate((w*c,w*c,w*10))),
            (upper_x*upper_x,h0*h0,np.concatenate((w*d,w*d,w*10))))


def sums(grid,pl,ph):
    out=[]
    for (x,h,w),(y,f,_),p in ((grid[0],grid[1],ph),(grid[1],grid[0],pl)):
        y0=w*atten(f+p*y)
        y1=y0*x
        y2=y1*x
        out.append([np.sum(u) for u in (y0,y1,y2,y2*x,h*y0,h*y1,h*y2)])
    return out


def enclosed(grid,p):
    demand(p.lo>0 and p.hi<4*S,"p budget")
    low,high=sums(grid,p.lo/S,p.hi/S)
    result=[]
    for u,v in zip(low,high):
        demand(0<=u<100 and 0<=v<100,"roundoff scale")
        l=round(float(u)*DEN)*(S//DEN)
        h=round(float(v)*DEN)*(S//DEN)
        result.append(I(max(0,l-PAD.hi),h+PAD.hi))
    return result


def conditions(vals,p):
    a,b,c,d,e,f,g=vals
    # Derivative of the numerator along dp / d log B = p / 3.
    sign=a*c-3*b*b
    slope=6*b*f-e*c-a*g+p*(5*b*c-a*d)/3
    return sign,slope


@lru_cache(None)
def small():
    x,w=np.polynomial.legendre.leggauss(80)
    return (1+x)/2,w/2


def locate(a):
    """Floating predictor only. Neither the predicted value nor its sign is used as evidence."""
    grid=geometry(a,a,*small())
    lo,hi=.5,3.
    for _ in range(19):
        p=(lo+hi)/2
        x,y,z=sums(grid,p,p)[0][:3]
        if x*z<3*y*y:lo=p
        else:hi=p
    return (lo+hi)/2


def validate(arc):
    grid=geometry(arc.lo/S,arc.hi/S,*rule())
    guide=locate(mid(arc).lo/S)
    def value(j):
        return I(round(j*DEN)*(S//DEN))
    for spread in (2,4,8,16,32,64,128,256):
        offset=(arc.hi-arc.lo)/S*spread+0.00005
        p=I(value(guide-offset).lo,value(guide+offset).hi)
        if p.lo<=0 or p.hi>=4*S:break
        low=conditions(enclosed(grid,lower(p)),lower(p))[0]
        if low.hi>=0:continue
        high=conditions(enclosed(grid,upper(p)),upper(p))[0]
        if high.lo<=0:continue
        slope=conditions(enclosed(grid,p),p)[1]
        if slope.lo<=0:break
        return dict(a=arc.pair(),p=p.pair(),
                    strict=[fmt(-low.hi),fmt(high.lo),fmt(slope.lo)])


def cover(arc,depth=0):
    test=validate(arc)
    if test:return [test]
    demand(depth<21,"incomplete coverage "+str(arc.pair()))
    c=mid(arc)
    return cover(I(arc.lo,c.hi),depth+1)+cover(I(c.lo,arc.hi),depth+1)


def run():
    demand(np.finfo(np.float64).nmant==52 and np.geterr()["invalid"]!="ignore","binary64")
    mesh=[]
    for i in range(24):
        result=cover(I(i*S//32,(i+1)*S//32))
        print(i,len(result),flush=True)
        mesh.extend(result)
    demand(mesh[0]["a"][0]=="0" and mesh[-1]["a"][1]=="0.75" and
           all(x["a"][1]==y["a"][0] for x,y in zip(mesh,mesh[1:])) and
           9*pt(mesh[-1]["p"][0]).lo>16*S,"coverage and join")
    margins=[min(pt(row["strict"][j]).lo for row in mesh) for j in range(3)]
    return dict(**provenance(CODE,[]),passed=True,panels=PANELS,order=ORDER,
                tolerance=fmt(PAD.hi),numpy=np.__version__,minimum=[fmt(k) for k in margins],
                scope="A_c(b)-b^2 positive and decreasing for all b>0, with analytic small-b join",
                cells=mesh)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    write(args.output,run())
