"""A smooth thermal Gaussian allows logarithmically many amplitude bins.

The detector reports floor(|q|/r), capped at L, and r=A/L. It is not the
earlier q^2 detector. The known noise variance is the equilibrium empty
oscillator variance at T=0.16. Unobserved M may have any law independent
of that Gaussian. The finite-level smoothing rule is intentionally costly.
"""
import argparse
from fractions import Fraction
from pathlib import Path

from ft_tc_crossing_scaling_information import (
    S,I,ONE,ZERO,PI,pt,exp,power,verified,box,OUT as INFO,NORMAL,SOURCES,
    critical,interval,upper,demand,packed,provenance,write)

OUT=INFO.with_name("resolution.json")


def variance():
    x=exp(pt("-6.25"))
    return (1+x)/(2*(1-x))


def log_two():
    """2 atanh(1/3), positive remainder."""
    p=ONE/3
    y=ZERO
    for i in range(70):
        y+=2*p/(2*i+1)
        p/=9
    return y+I(0,(3*p).hi)


def decaying(x):
    demand(x.lo>=0,"decaying exponential")
    if not x.hi:
        return ONE
    if x.hi<=30*S:
        return exp(-x)
    y=decaying(x/2)
    return y*y


def design(N):
    demand(type(N) is int and N>1,"integer ring length")
    k=(N-1).bit_length()
    return Fraction(9*k,2),(4*k+6)//7


def correction(cap2,L):
    """Power-conservative bound on the bias for all hidden means."""
    V=variance()
    A=interval(cap2).sqrt()
    r=A/L
    demand(A.lo>=6*S and r.hi<=S and V.hi<=S,"central range")
    t=A/(2*V.sqrt())
    power_loss=512*V*V*(power(t,3)+3*t+3/t)*decaying(t*t/2)/(2*PI).sqrt()
    w=2*PI/r
    alias=1000*power(1+A+w,4)*decaying(V*w*w/2)
    return upper(alias+power_loss)


def scores(k,L,cap2):
    """Temperature-independent Sheppard corrections for the even powers."""
    if k==L:
        return Fraction(0),Fraction(0)
    step=Fraction(cap2)/(L*L)
    y=step*(2*k+1)**2/4
    return y-step/12,y*y-step*y/2+7*step*step/240


def classifier(hist,cap2,L):
    """Finite 5 percent level under the known independent Gaussian null.

    hist maps integer codes to counts. Use exact input A^2=cap2 and L,
    and a predeclared sample size. Small n or a broad alias bound gives
    an inconclusive answer. This routine illustrates asymptotic attainment.
    """
    demand(not isinstance(cap2,float) and type(L) is int and L>=1,
           "exact detector settings")
    C=Fraction(cap2)
    demand(C>0,"positive detector span")
    moments=[Fraction(0)]*6
    n=0
    for k,w in hist.items():
        demand(type(k) is int and 0<=k<=L and type(w) is int and w>=0,
               "nonnegative code counts")
        a,b=scores(k,L,C)
        hi=4*C if k==L else C*(k+1)**2/(L*L)
        terms=(a,b,a*a,b*b,a*b,hi)
        moments=[u+w*v for u,v in zip(moments,terms,strict=True)]
        n+=w
    demand(n>0,"empty sample")
    a,b,aa,bb,ab,hi=[v/n for v in moments]
    if C<36 or C>L*L or hi>=C/24 or n<46080:
        return dict(reject=False,reason="range, mean, or count")
    residual=bb-b*b
    if aa>a*a:
        residual-=(ab-a*b)**2/(aa-a*a)
    B=interval(3*C*C)
    sn=(n*ONE).sqrt()
    u=sn.sqrt().sqrt().inv()
    eps=6*power(u.sqrt().sqrt(),3)
    cost=sn.inv()+5*eps/162
    bias=correction(C,L)
    if (interval(residual).sqrt()-pt("2").sqrt()*u*B).lo<=0 or (
            cost.hi>=pt(".03").lo or bias.hi>interval(C*C).lo):
        return dict(reject=False,reason="residual, smoothing, or alias")
    z=upper(critical(upper(pt(".95")+cost))+eps)
    x=min(C/4,max(0,3*a))
    step=x*x/3-Fraction(bias.hi,S)
    mean=interval(b-2*x*a+step)
    norm=interval(bb-4*x*ab+4*x*x*aa+2*step*(b-2*x*a)+step*step).sqrt()
    slope=interval(3*C)
    value=sn*mean-z*(norm+u*B)-3*power(z*slope,2)/(4*sn)
    return dict(reject=value.lo>0,n=n,**packed(margin=value,
                reserve=cost,threshold=z,alias_error=bias))


def constants():
    row=verified(INFO)
    alt=verified(NORMAL)["cold"]
    s=variance()
    V=box(row["V"])
    W=V-s
    demand(not (box(alt["empty_variance"])-s).sign() and
           W.lo>s.hi and 2*V.lo>8*s.hi,"thermal and excess variance")
    critical_r=2*PI*PI*s
    low=(2*W).sqrt()-(2*s).sqrt()
    high=(2*V).sqrt()
    lg=log_two()
    a=9/(2*lg)
    h=9*49*lg/32
    ell=4/(7*lg)
    demand(a.lo>2*V.hi and h.hi<critical_r.lo,
           "strictly resolving design")
    return dict(**packed(known_variance=s,observed_variance=V,hidden_variance=W,
                critical_width2_logN=critical_r,
                necessary_cap_over_sqrtlogN=low,
                sufficient_cap_over_sqrtlogN=high,
                necessary_levels_over_logN=low/critical_r.sqrt(),
                sufficient_levels_over_logN=high/critical_r.sqrt(),
                design_width2_logN=h,design_cap2_over_logN=a,
                design_levels_over_logN=ell,ln2=lg),
                T=".16",k="ceil(log2 N)",cap2="9*k/2",levels="ceil(4*k/7)")


def run():
    return dict(**provenance((*SOURCES,"crossing_scaling_information",
                 "crossing_scaling_resolution"),(INFO,NORMAL)),
                 passed=True,constants=constants(),
                 scope="Asymptotic blind sign detection with a known empty "
                 "Gaussian, uniform bins in |q|. iid cost of order N^2. The "
                 "width threshold is sharp off equality. The separate cap "
                 "bounds and constants for the number of levels leave a gap.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,default=OUT)
    dest=cli.parse_args().output
    if dest.exists():
        raise FileExistsError(dest)
    write(dest,run())
