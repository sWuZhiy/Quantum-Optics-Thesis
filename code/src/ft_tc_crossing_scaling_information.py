"""Sharp large-ring IID cost and resolution for blind negative-Binder tests.

Unknown-null class: all raw-q laws with positive second moment, finite
fourth moment and U>=0.  The physical alternative is a fixed equilibrium
sequence, not a fitted family.  The coefficients below are limits, not
finite-ring sample guarantees.  classifier() is the deliberately conservative
finite-level construction used to attain the limit.
"""
import argparse
from fractions import Fraction
from math import factorial
from pathlib import Path

from ft_tc_crossing_fredholm import (
    S,I,ONE,ZERO,pt,pm,exp,power,upper,lower,demand)
from ft_tc_crossing_scaling import packed
from ft_tc_crossing_scaling_asymptotic import (
    PI,SOURCES,OUT as NORMAL,DELTA,G)
from ft_tc_upper_join import verified,box
from ft_tc_scale_field import provenance
from ft_tc_global_report import write

OUT=NORMAL.with_name("information.json")
ALPHA=pt(".05")
HALF=ONE/2


def cdf(z):
    """Normal CDF on [0, 3], integrated Taylor formula with Lagrange tail."""
    demand(0<=z.lo<=z.hi<=3*S,"CDF argument")
    a=-z*z/2
    v=p=ONE
    for j in range(1,91):
        p=p*a/j
        v+=p/(2*j+1)
    v+=pm(power(9*HALF,91)/factorial(91))
    return HALF+v*z/(2*PI).sqrt()


def critical(level):
    """Upround a positive normal quantile by monotone bisection."""
    demand(pt(".90").lo<=level.lo<=level.hi<=pt(".98").hi,"quantile")
    a,b=S,3*S
    for _ in range(96):
        t=(a+b)//2
        v=cdf(I(t))
        if v.hi<level.lo:
            a=t
        elif v.lo>level.hi:
            b=t
        else:
            break
    demand(cdf(I(a)).hi<level.lo and cdf(I(b)).lo>level.hi,"CDF bracket")
    return I(a,b)


def abs_shift():
    """E |Z^2 - 3|, Z standard normal."""
    x=pt("3").sqrt()
    return 2+4*(x*exp(-3*HALF)/(2*PI).sqrt()-2*(1-cdf(x)))


def separation(excess,k):
    """Limit of inf_c E[(1-X)(X-c)^2] for X=cos(k M)."""
    a,b,c=[exp(-excess*k*k*j*j/2) for j in (1,2,3)]
    A=1-a
    B=1-2*a+b
    C=HALF-3*a/4+b/2-c/4
    x=-B/(2*A)
    demand(x.mag()<S,"interior minimizer")
    gap=C-B*B/(4*A)
    demand(gap.lo>0,"nonzero trinary separation")
    return packed(frequency=k,score=gap,minimizer=x,
                  residual=(gap/(2*k*k)).sqrt())


def threshold(V,U,d,weight,z):
    """d=lim N*bin_width, weight=lim N*sqrt(C)*exp[-C/(2V)]."""
    width_loss=d*V*abs_shift()
    saturation_loss=weight*8*V*V/(2*PI*V).sqrt()
    signal=-3*U*V*V-width_loss-saturation_loss
    out=packed(width=d,weight=weight,width_loss=width_loss,
               saturation_loss=saturation_loss,signal=signal)
    if signal.hi<=0:
        return dict(attainable_at_n2=False,**out)
    demand(signal.lo>0,"undecided asymptotic margin")
    coefficient=96*z*z*power(V,4)/(signal*signal)
    return dict(attainable_at_n2=True,**out,
                **packed(shots_per_N2=coefficient))


def interval(x):
    q=Fraction(x)*S
    return I(q.numerator//q.denominator,-(-q.numerator//q.denominator))


def profile(hist,bits,cap):
    """Lower per-code quadratic score and a uniform empirical norm floor."""
    demand(type(bits) is int and 1<=bits<=128 and not isinstance(cap,float),
           "use exact calibration")
    L=(1<<bits)-1
    C=Fraction(cap)
    demand(C>0,"positive cap")
    n=0
    raw=[0]*4
    for k,w in hist.items():
        demand(type(k) is int and 0<=k<=L and type(w) is int and w>=0,
               "integer histogram")
        n+=w
        raw=[r+w*k**j for j,r in enumerate(raw,1)]
    demand(n>0,"empty histogram")
    delta=C/L
    a,b,c,d=[u*delta**j/n for j,u in enumerate(raw,1)]
    res=d-b*b
    if b>a*a:
        res-=(c-a*b)**2/(b-a*a)
    x=min(3*a,C)
    first=second=0
    for k,w in hist.items():
        y=min(C,min((k+1)*delta,max(x,k*delta)))
        Q=y*y-2*y*x+x*x/3
        first+=w*Q
        second+=w*Q*Q
    m=interval(res).sqrt()-interval(2*C*delta)
    return n,interval(C),interval(delta),m,interval(first/n),interval(second/n).sqrt()


def classifier(hist,bits,cap):
    """Rigorous finite-level version of the asymptotically sharp test.

    Much less useful at modest sample counts than the separate finite-ring
    detector. The normal smoothing penalty vanishes only very slowly.
    """
    n,C,delta,m,F,R=profile(hist,bits,cap)
    sn=(n*ONE).sqrt()
    u=sn.sqrt().sqrt().inv()  # n^(-1/8)
    v=u.sqrt().sqrt()
    eps=6*power(v,3)          # 6 n^(-3/32)
    cost=sn.inv()+5*eps/162
    if (m-pt("2").sqrt()*u*C*C).lo<=0 or cost.hi>=pt(".03").lo:
        return dict(reject=False,n=n,reason="small estimated norm or sample",
                    **packed(residual=m,reserve=cost))
    z=upper(critical(upper(1-ALPHA+cost))+eps)
    # The norm of the unknown null score is <= its empirical norm
    # plus C^2 n^(-1/8) except on the event already charged to cost.
    margin=lower(sn*F-z*(R+u*C*C)-3*power(sn*delta+z*C,2)/sn)
    return dict(reject=margin.lo>0,n=n,
                **packed(margin=margin,residual=m,reserve=cost,threshold=z))


def run():
    source=verified(NORMAL)
    cold=source["cold"]
    T=box(cold["T"])
    V=box(cold["physical_variance"])
    U=box(cold["physical_NU"])
    demand(T.lo==T.hi==pt(".16").lo and U.hi<0 and V.lo>S,"normal alternative")
    z=critical(1-ALPHA)
    demand(z.hi-z.lo<S//10**25,"quantile resolution")
    dcrit=-3*U*V/abs_shift()
    levels=2*V/dcrit
    # C=2V[log N+0.5 log log N+s] gives weight sqrt(2V) exp(-s).
    onset=-3*U*PI.sqrt()/8  # critical exp(-s) for N delta -> 0
    demand(exp(pt("3.9")).hi<onset.lo<onset.hi<exp(pt("4.1")).lo,
           "saturation transition")
    plans={}
    for delta in (0,100,500,1200):
        plans[f"width_{delta}"]=threshold(V,U,delta*ONE,ZERO,z)
    for offset in (-5,-3,0):
        plans[f"tail_{offset}"]=threshold(V,U,ZERO,
                (2*V).sqrt()*exp(-offset*ONE),z)
    demand(not plans["width_1200"]["attainable_at_n2"] and
           not plans["tail_-5"]["attainable_at_n2"] and
           plans["tail_-3"]["attainable_at_n2"],"identifiability regimes")
    demand((2*V).lo>6*S and (2*V).hi<7*S,"cap coefficients")
    return dict(**provenance((*SOURCES,"crossing_scaling_information"),
                             (NORMAL,)),
        **packed(T=T,delta=DELTA,g=G,U_coefficient=U,V=V,
        normal_quantile=z,absolute_shift=abs_shift(),
        critical_width=dcrit,critical_levels=levels,
        critical_cap=2*V,critical_exp_minus_s=onset),
        trinary=separation(box(cold["excess_variance"]),pt(".5")),
        passed=True,plans=plans,scope="Optimal asymptotic coefficient only, "
        "single prespecified setting. Uniform level 5 percent over all q laws "
        "with finite fourth and positive second moments, U>=0. At least 95 "
        "percent power against the listed equilibrium alternative.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,default=OUT)
    dest=cli.parse_args().output
    if dest.exists():
        raise FileExistsError(dest)
    write(dest,run())
