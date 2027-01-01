"""Numerical counterchecks in the yy/z/x model of Gammelmark & Molmer.

arXiv:1102.1905 Eq. (8). These are our cuts and our observables, not
phase-point values quoted from the paper. Energy in units J, omega=J.
"""
import argparse
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance


@lru_cache(None)
def nodes(n):
    return np.cos(np.pi*(np.arange(n)+.5)/n)


def therm(u,t,n):
    c=nodes(n)
    e=np.sqrt((u-1)**2+2*u*(1-c))
    a=np.ones(n) if t==0 else np.tanh(e/t)
    # L=log(1+exp(-2 E/t)). Keep the small thermal correction.
    l=np.zeros(n) if t==0 else np.log1p(np.exp(-2*e/t))
    p=(e+t*l).mean()
    ts=(t*l+e*(1-a)).mean()
    q=(u-c)/e
    m=(a*q).mean()/(2*u)
    b=(1-a*a)/t if t else 0.
    f=(2*m-((1-q*q)*a/e+b*q*q).mean())/(8*u*u)
    mt=-((u-c)*b).mean()/(2*u*t) if t else 0.
    return p,ts,m,f,mt


def arc(h,t,n,check=False):
    p0,s0,m0,_,_=therm(h,t,n)
    def w(u):
        return (therm(u,t,n)[0]-p0)/(u*u-h*h)
    def eq(u):
        return therm(u,t,n)[2]-w(u)
    guess=minimize_scalar(lambda u:-w(u),bounds=(h+1.e-6,2.1),method="bounded",
                          options={"xatol":1e-12})
    radius=min(.002,.3*(guess.x-h))
    u=brentq(eq,guess.x-radius,guess.x+radius,xtol=1e-13)
    p,s,m,f,_=therm(u,t,n)
    M=w(u)
    demand(f>0 and m0<M and abs(M-m)<1e-10 and u<1/(2*M),"maximum")
    if check:
        grid=np.linspace(h,1/(2*M),513)[1:,None]
        e=np.sqrt((grid-1)**2+2*grid*(1-nodes(n)))
        v=e if t==0 else e+t*np.log1p(np.exp(-2*e/t))
        demand(((v.mean(axis=1)-p0)/(grid[:,0]**2-h*h)).max()<=M+1e-12,"competing level")
    return dict(u=u,M=M,P=M*(u*u-h*h),Q=s-s0,F=f)


def compute(h,n):
    y=arc(h,0,n,True)
    tcp=brentq(lambda t:therm(h,t,n)[3],.03,1.5)
    tr=np.linspace(.02,tcp-.008,121)
    z=[arc(h,t,n) for t in tr]
    def refine(key,sign):
        j=int(np.argmax([sign*v[key] for v in z]))
        if sign*y[key]>=sign*z[j][key]-1.e-11:
            return dict(t=0.,**y)
        demand(0<j<len(z)-1,"unbracketed")
        opt=minimize_scalar(lambda t:-sign*arc(h,t,n)[key],bounds=(tr[j-1],tr[j+1]),
                            method="bounded",options={"xatol":1.e-11})
        return dict(t=opt.x,**arc(h,opt.x,n,True))
    tp=refine("P",1)
    vals=[refine("Q",k) for k in (-1,1)]
    u=y["u"]
    roots=[brentq(lambda t:arc(h,t,n)["Q"],tr[j],tr[j+1])
           for j in range(len(z)-1) if z[j]["Q"]*z[j+1]["Q"]<0 and abs(z[j]["Q"])>1e-12]
    _,_,a,_,at=therm(h,tcp,n)
    return dict(h=h,zero=y,tcp=tcp,ratio_tcp=tcp*at/a,
                gap_difference=2*(u+h-2),normal_coefficient=u*u-h*h-y["M"]/(2*y["F"]),
                photon=tp,positive=vals[1],negative=vals[0],zeros=roots,
                check=arc(h,.15,n,True))


def run():
    data=[]
    for n in (192,384,768):
        # Equality of excitation gaps u0-1 = 1-h.
        root=brentq(lambda h:arc(h,0,n)["u"]+h-2,.4,.8)
        cases=[compute(h,n) for h in (.1,.3,.5,.9)]
        demand(all(z["ratio_tcp"]<0 for z in cases),"tricritical sign")
        demand(cases[-1]["photon"]["P"]>1.01*cases[-1]["zero"]["P"] and
               cases[-1]["photon"]["Q"]<0,"opposite orientation")
        data.append(dict(n=n,root=root,cases=cases))
    meta=provenance(("scaleup_axes","scale_field","open_trace","global_report"))
    meta["J"]="1"
    return dict(**meta,passed=True,settings=data,
                axes="yy/z/x; J positive in -J; t=T/J, h=h_static/J, omega=J",
                scope="Our reconstruction of arXiv:1102.1905 (8), numerical, no interval guarantees.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    write(args.output,run())
