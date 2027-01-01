"""All-temperature exclusion of the photon maximum at T>0 when Delta=0.

The energy integrals need only a lower Riemann sum at one fixed field
bracket. No field grid enters this result.  See the zero-section proof.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

from ft_tc_enclosure import I,ONE,S,scaled,fmt
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_global_report import write
from ft_tc_upper_bounds import enclose


def ground(h,degree=76):
    """Bound p, h p'-2[p-p(0)] by the positive squared binomial series."""
    a=F(2,5)
    r=(a/h)**2
    c=F(1)
    p,s=F(0),F(0)
    for m in range(degree):
        p+=c
        s+=(2*m+1)*c
        c*=r*(F(1-2*m,2*m+2))**2
    pmax=p+c/(1-r)
    smax=s+c*((2*degree+1)/(1-r)+2*r/(1-r)**2)
    interval=lambda x,y:I(enclose(x).lo,enclose(y).hi)
    return interval(h*p/2,h*pmax/2),interval(a-h*smax/2,a-h*s/2)


@lru_cache(None)
def cosines(n):
    """Closed grid cos(j*pi/n) by repeated half angles."""
    if n==1:
        return [ONE,-ONE]
    demand(n%2==0,"dyadic grid")
    prev=cosines(n//2)
    vals=[((1+y)/2).sqrt() for y in prev]
    return vals+[-y for y in vals[-2::-1]]


def endpoint():
    a=F(2,5)
    lo,hi=F(58,100),F(582,1000)
    demand(ground(lo)[1].lo>0>ground(hi)[1].hi and (lo/a)**2>2,"root bracket")
    for _ in range(54):
        h=(lo+hi)/2
        sign=ground(h)[1].sign()
        demand(sign,"series accuracy")
        if sign>0:
            lo=h
        else:
            hi=h
    p=I(ground(lo)[0].lo,ground(hi)[0].hi)-enclose(a/2)
    h=I(enclose(lo).lo,enclose(hi).hi)
    demand(p.lo>scaled(".1"),"low-field cutoff")
    return dict(h=h.pair(),P=p.pair(),g=(h/(4*p.sqrt())).pair(),
                gap=(h-enclose(a)).pair())


def integral(n=32,steps=128):
    pt=lambda x:I(scaled(x))
    ta,tb=pt(".04"),pt(".19")
    a,h,w=pt(".4"),pt(".582"),pt(".42")
    demand((pt(".58")*pt(".58")-a*a).lo>= (w*w).hi,"AM-GM")
    demand((3*tb*3*tb).lo>(2*a*a).hi,"Matsubara high temperature")
    def energy(c):
        return (h*h+a*a-2*a*h*c).sqrt()
    edge=energy(cosines(8)[1])
    ratio=w*((a-edge)/ta).exp()/(32*ta)
    demand(edge.hi<a.lo and ratio.lo>S,"cold interval")
    energies=[energy(c) for c in cosines(n)[1:]]
    lower=None
    for k in range(steps):
        left=ta+k*(tb-ta)/steps
        right=ta+(k+1)*(tb-ta)/steps
        trial=sum(1/(1+(e/left).exp()) for e in energies)*(w+2*left)/n
        cap=2*right*(-a/right).exp()
        r=(trial/cap).lo
        lower=r if lower is None else min(r,lower)
    demand(lower>S,"thermal partition")
    return dict(cold=ta.pair(),upper=tb.pair(),K=n,steps=steps,edge=edge.pair(),
                cold_ratio=ratio.pair(),minimum_ratio=fmt(lower))


def run():
    return dict(**provenance(("scaleup_field_zero","enclosure","global_report","upper_bounds",
                             "open_trace","scale_field")),passed=True,delta="0",
                endpoint=endpoint(),thermal=integral(),
                scope="Every positive-temperature coherent jump is below its T=0 value at Delta=0.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    z=run()
    print(z["endpoint"],z["thermal"])
    write(args.output,z)
