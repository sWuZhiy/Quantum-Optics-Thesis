"""Detector model for a single-well counterexample.

IID shots, calibrated zero. Efficiencies may vary from shot to shot and
are independent of the quadrature. No distribution of efficiencies assumed.
Noise variance is in units of the undiluted vacuum quadrature variance.
"""
import argparse
from math import comb,prod
from pathlib import Path

from ft_tc_crossing_fredholm import (
    I,S,ONE,ZERO,pt,upper,lower,fmt,exp,demand,SOURCES
)
from ft_tc_upper_join import verified,box
from ft_tc_global_report import write
from ft_tc_scale_field import provenance

CODE=(*SOURCES,"upper_join","crossing_loss")
BITS=16


def power(x,j):
    return prod([x]*j,start=ONE)


def upper_moments(u2,g,r):
    """Moments of sqrt(g) X + sqrt(r) Z (Z independent standard normal)."""
    moments=[ONE]
    for k in range(1,len(u2)):
        v=ZERO
        for j in range(k+1):
            d=k-j
            v+=comb(2*k,2*j)*prod(range(1,2*d,2))*power(g,j)*power(r,d)*u2[j]
        moments.append(upper(v))
    return moments


def given(state,central,row,dr):
    demand(state["N"]==row["n"] and state["T"]==pt(row["T"]).pair() and
           state["proof"]["U"]==row["U"] and dr.lo>=0 and dr.hi<=pt(row["common"]).lo,
           "common calibrated perturbation")
    c=dr*sum(pt(x) for x in row["rates"])
    delta=I(exp(-c).lo,exp(c).hi)
    u=ONE-(ONE-box(row["U"]))*delta
    demand(u.sign() and u.sign()==box(row["U"]).sign(),"sign retained")
    mu=[ONE]
    tau=box(state["tau"])
    for j in range(1,5):
        if j<=2:
            base=box(central["P"+str(j)])
        else:
            base=box(state["upper"][j])/box(state["lower"][0])
        ratio=delta if j<=2 else I(0,exp(c*j/2).hi)
        mu.append(base*ratio/power(tau,2*j))
    demand(mu[1].lo>S,"signal exceeds vacuum variance")
    return u,mu


def after_loss(u,mu,eta,added):
    # Bhatia-Davis / mean^2, optimized over an unknown mean in [l,h].
    lo=lower(eta)
    hi=upper(eta)
    demand(0<lo.lo<=hi.hi<=S and added.lo>=0,"physical detector")
    cv2=upper((hi-lo)*(hi-lo)/(4*lo*hi))
    sub=upper(power(ONE-1/mu[1],2))
    if u.sign()==1:
        raw=lower(lower(u)*(1+cv2)-cv2*sub)
        # Include zero variance even when (1-1/mu)^2 < U.
        gap=lower(I(min(u.lo,raw.lo)))
    elif u.sign()==-1:
        gap=lower(-u)
    else:
        raise ValueError("input has unresolved sign")
    demand(gap.lo>0,"transmission variation could reverse the sign")
    # The same mean appears in both numerator and denominator of U.
    r=lo*lower(mu[1])
    dilute=lower(r/(r+1-lo+upper(added)))
    m=upper_moments(mu,hi,1-lo+upper(added))
    m[1]=ONE+eta*(mu[1]-1)+added
    return dict(cv2=cv2,dilution=dilute,signal=lower(gap*dilute*dilute),
                gap=lower(3*gap*r*r),moment=m)


def ceil(x):
    return -(-x.hi//S)


def robust(var,r):
    # Catoni score psi, n >= 2 log(160) (v+r^2) / r^2.
    tuning=lower(r/(var+r*r))
    h=lower(tuning*r-tuning*tuning*(var+r*r)/2)
    demand(h.lo>0,"bounded-variance concentration")
    n=ceil(pt("5.08")/h)
    return n,fmt(tuning.lo)


def schedule(var,s2,mu,c,radius):
    options=[]
    # Each estimate is a scalar monotone root, using the same shots.
    dist=I((mu-c).mag())
    for i in range(1,36):
        a=lower((100-i)*radius/100)
        d=I((dist*dist+(radius-a)/3).sqrt().lo-dist.hi-2)
        demand(d.lo>0 and (a+6*dist*d+3*d*d).hi<=radius.lo,"score allocation")
        n1,p1=robust(var,a)
        n2,p2=robust(s2,d)
        options.append((max(n1,n2),i,a,d,p1,p2))
    n,j,a,d,p1,p2=min(options)
    return dict(shots=n,reserve=j,score=fmt(a.lo),mean=fmt(d.lo),
                score_alpha=p1,mean_alpha=p2)


def detector(moment,gap,span):
    """Floor |Y|, saturate, then square. Keep the individual and joint biases."""
    delta=ONE*span/(1<<BITS)
    cap=power(delta*((1<<BITS)-1),2)
    _,p,s,_,f=moment
    e1=upper(2*delta*p.sqrt()+27*f/(256*power(cap,3)))
    e2=upper(4*delta*(p*s).sqrt()+f/(4*cap*cap))
    minus,plus=e2,upper(6*p*e1)
    if (gap-minus-plus).lo<=0:return
    mu=I(max(0,(p-e1).lo),p.hi)
    c=I((mu.lo+mu.hi)//2)
    var=upper(f+27*power(c,3)*upper(p))
    s2=upper(s-lower(mu)*lower(mu))
    demand(s2.lo>0,"variance")
    radius=lower((gap-minus-plus)*499/1000)
    sign=lower((gap-I(max(minus.hi,plus.hi)))*999/1000)
    demand((minus+plus+2*radius).hi<gap.lo and
           (sign+I(max(minus.hi,plus.hi))).hi<gap.lo,"strict separation")
    return dict(span=span,step=fmt(delta.hi),bias_down=fmt(minus.hi),bias_up=fmt(plus.hi),
                V=fmt(var.hi),s2=fmt(s2.hi),mu=mu.pair(),c=fmt(c.lo),radius=fmt(radius.lo),
                blind=schedule(var,s2,mu,c,radius),
                classification=schedule(var,s2,mu,c,sign))


def pack(u,mu,eta,added):
    res=after_loss(u,mu,eta,added)
    moment=res.pop("moment")
    return dict(source_U=u.pair(),Y2_to_Y8_hi=[fmt(v.hi) for v in moment[1:]],
                **{k:v.pair() for k,v in res.items()}),moment,res["gap"]


def pair(rows,n,raw,dr,eta,added):
    inp=[given(raw[k],raw["sampling"]["moments"][i],rows[i],dr)
         for i,k in enumerate(("cold","hot"))]
    a,b=(pack(u,mu,eta,added) for u,mu in inp)
    choices=[]
    for span in (12,14,16,18,20,24,28,32,36,40,48,56,64,80,96,112,128):
        c=detector(a[1],a[2],span)
        h=detector(b[1],b[2],span)
        if c and h:
            choices.append((c["blind"]["shots"]+h["blind"]["shots"],span,c,h))
    if not choices:
        return dict(N=n,radius=dr.pair(),eta=eta.pair(),extra_variance=added.pair(),
                    span=None,combined=None,cold=a[0],hot=b[0])
    total,span,c,h=min(choices)
    return dict(N=n,radius=dr.pair(),eta=eta.pair(),extra_variance=added.pair(),
                span=span,combined=total,cold=dict(**a[0],**c),hot=dict(**b[0],**h))


def run(rounded,calib):
    q=verified(rounded)
    a=verified(calib)
    demand(q["passed"] and a["passed"] and q["task"]=="rounded" and
           pt("5.08").exp().lo>160*S,"input and 8 risk terms")
    rows=[]
    for raw in q["rows"]:
        n=raw["N"]
        records=[row for row in a["data"] if row["n"]==n]
        demand(len(records)==2,"both temperatures")
        for eta,added in ((I(pt(".45").lo,pt(".55").hi),I(0,S)),
                          (pt(".5"),ONE),(pt(".1"),ONE),(ONE,ZERO)):
            for dr in (ZERO,pt(".000001"),pt(".00001")):
                r=pair(records,n,raw,dr,eta,added)
                print(n,fmt(dr.hi),r["eta"],fmt(added.hi),r["combined"])
                rows.append(r)
    return dict(**provenance(CODE,[rounded,calib]),passed=True,bits=BITS,
           risk="<=0.05 per specified pair, independent of the unknown sign",
           model="sqrt(eta)*q + sqrt(1-eta+added)*Z, q=a+a^dagger, centered, "
                 "Z normal, fixed parameters, iid transmission independent of q,Z",
           rows=rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("rounded","calib","output"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    if a.output.exists():raise FileExistsError(a.output)
    write(a.output,run(a.rounded.resolve(),a.calib.resolve()))