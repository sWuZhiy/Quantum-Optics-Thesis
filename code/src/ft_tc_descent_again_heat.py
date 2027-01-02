"""Certify that the latent-heat maximum is above the optical exclusion temperature."""
from fractions import Fraction as F
import argparse
from pathlib import Path
import os
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"
from ft_tc_descent_again_probe import (I,S,ONE,N,ip,load,exp_coeff,convolve,lower_polynomial,
                                      power,Point,fmt,demand,provenance,write)
from ft_tc_descent_again_cover import EPS,DC,WIDTH,scalar,verified
from ft_tc_descent_again_tail import CODE
from ft_tc_descent_again_reference import MIN_M,L,REF

MODULES=(*CODE,"descent_again_heat")
COLD=F(52,5)
NEXT=F(8)
WITNESS=F(6)
LOWER=F("6.2")
CASE=F(".33")
X=F(".26")
CM=F(".272736")
PAD=F(".000410")
PRICE=F(".275925")
ABOVE=F(".275585")


def normal(b):
    """Shifted normal pressure, T s and subleading transfer root ratio."""
    d=I(ip(DC-WIDTH).lo,ip(DC+WIDTH).hi)
    beta=ip(b)
    v=(-d*beta).exp()
    a=d+ip(F(".8"))
    z=(-a*beta).exp()
    disc=((1-v)*(1-v)+4*z).sqrt()
    u=2*z/(1-v+disc)
    demand(0<u.lo<=u.hi<S,"log series")
    r=u-u*u/2+I(0,(power(u,3)/3).hi)
    derivative=(-d*v+((1-v)*d*v-2*a*z)/disc)/(2*(1+u))
    rho=(v-u)/(1+u)
    demand(0<rho.lo<=rho.hi<S,"normal ratio")
    return r/beta,r/beta-derivative,rho


def positive_line(poly,end):
    """Outward lower bound on [0,end], with end at most one."""
    def visit(a,b,k):
        v=poly[-1]
        for c in reversed(poly[:-1]):
            v=c+v*(a if v>=0 else b)//S
        if v>0 or k>=18:
            return v,1
        m=(a+b)//2
        l,n=visit(a,m,k+1)
        if l<=0:
            return l,n
        r,j=visit(m,b,k+1)
        return min(l,r),n+j
    demand(0<end<=1,"field domain")
    low,pieces=visit(0,ip(end).hi,0)
    demand(low>0,"field polynomial "+str(fmt(low)))
    return dict(margin=fmt(low),pieces=pieces)


def pressure_floor(data,cut):
    """Exclude all 0<x<=cut at the witness with an exact zero at x=0."""
    beta=data.b
    _,_,rho=normal(beta)
    z=ip(beta*PRICE)
    demand(data.edge==1 and N==8,"unit interval")
    # q(t)=t^6 (t-rho)^2 vanishes at the smaller root at zero field.
    coeffs=(rho*rho,-2*rho,ONE)
    y=[v*(1-rho)*(1-rho) for v in exp_coeff(N*z)]
    lhs=y+[I(0)]*(len(y)-1)
    for n,c in zip((6,7,8),coeffs,strict=True):
        amp=ip(beta*n*EPS).exp()
        row=[v*I(amp.inv().lo,amp.hi) for v in data.lines[n-1]]
        row[0]=1+power(rho,n)
        exp=exp_coeff((N-n)*z)
        l=convolve([t.lo for t in row],[t.lo for t in exp],False)
        h=convolve([t.hi for t in row],[t.hi for t in exp],True)
        lhs=[s-c*I(a,b) for s,a,b in zip(lhs,l,h,strict=True)]
    demand(lhs[0].lo<=0<=lhs[0].hi,"exact constant")
    return positive_line([t.lo for t in lhs[1:]],cut)


def cold(data):
    p0=normal(COLD)[0]
    demand(data.b==NEXT and data.edge==1 and
           (ip((MIN_M-CM)*L**2)-p0).lo>0,"trial at T=0 field")
    shifted=[[v*ip(-n*NEXT*PAD).exp() for v in row] for n,row in enumerate(data.lines,1)]
    poly=lower_polynomial(shifted,[3900000],ip(CM*NEXT))
    test=positive_line(poly,F(1))
    demand(16*CM**2>1,"tail slope")
    peak=(normal(NEXT)[0]+ip(PAD+EPS))*ip(NEXT/(COLD-NEXT))
    return dict(**test,normal=p0.pair(),pressure_floor=str(CM),constant=str(PAD),
                beta=str(COLD),next_beta=str(NEXT),Q_abs_upper=fmt(peak.hi)),peak.hi


def witness(current,lower):
    a=current.at(CASE)
    demand(a["lo"]-EPS/CASE>PRICE,"trial pressure")
    fields=pressure_floor(current,X)
    b=lower.exclude(X,ABOVE)
    p,s,_=normal(WITNESS)
    q=normal(LOWER)[0]
    demand(PRICE>ABOVE and LOWER>WITNESS,"pressure order")
    heat=(p-q+ip((PRICE-ABOVE)*X-EPS))*ip(LOWER/(LOWER-WITNESS))-s
    return dict(beta=str(WITNESS),previous_beta=str(LOWER),s=str(CASE),trial=scalar(a),
                x_min=str(X),m=str(PRICE),small=fields,previous=b,
                normal=p.pair(),normal_heat=s.pair(),Q_lower=fmt(heat.lo)),heat.lo


def run(folder):
    tables,files=load(folder)
    files.extend([folder/"tail.json",folder/"reference.json"])
    info=provenance(MODULES,files)
    t,r=map(verified,files[-2:])
    demand(t["passed"] and r["passed"] and F(r["reference"][0])==REF and
           F(t["panels"][0]["T_min"])==1/COLD and
           list(map(F,t["panels"][0]["d"]))==[DC-WIDTH,DC+WIDTH],"prior")
    c,u=cold(Point(tables,NEXT))
    w,v=witness(Point(tables,WITNESS),Point(tables,LOWER))
    demand(v>u and info==provenance(MODULES,files),"heat location or source drift")
    return dict(**info,passed=True,delta=list(map(str,(DC-WIDTH,DC+WIDTH))),
                cold=c,witness=w,margin=fmt(v-u),
                scope="All signed or absolute Q maximizers are in the certified P<P0 interval.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    path=p.parse_args().output
    write(path,run(path.resolve().parent))
