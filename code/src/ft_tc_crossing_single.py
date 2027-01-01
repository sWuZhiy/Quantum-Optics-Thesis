"""Certify a single macroscopic well at two rounded experimental settings.

Use normalized Fredholm floors and ceilings, then differentiate at a
moving root. All field comparisons cover the continuum of real fields.
"""
import argparse
from math import comb
from pathlib import Path

from ft_tc_crossing_monotone import (
    FILES,Fredholm,I,S,ONE,ZERO,pt,END,power,exp,taylor_exp,
    fields,positive,demand,fmt,inputs,series,conv,provenance,write
)
from ft_tc_upper_join import verified,box

DELTA=".04482"
COUPLING=".427"
SOURCES=(*FILES,"crossing_single")


def mul(a,b):
    return conv(a,b,len(a)+len(b)-2)


def poly(a,n):
    q=[ONE]
    for j in range(n):q=mul(q,a)
    return q


def accumulate(a,p,sign):
    demand(len(p)<=len(a),"array length")
    for i,z in enumerate(p):
        a[i]+=sign*z


def certify(z,m,low,high,left,right):
    b=z.b
    p,q=fields([u[0] for u in z.e],b,right)
    K=9
    price=m*b
    budget=0
    for j in range(12):
        segment=right*I((S*j)//12,(S*(j+1)+11)//12)
        budget=max(budget,(series(p[1],segment)*series(high,segment)
                         *exp(-price*segment)).hi)
    demand(budget<8*S,"derivative tail and norm")
    lower=[ZERO]*160
    upper=[ZERO]*160
    # For the interpolation parameter s=0..1 use Bernstein positivity;
    # low(x)+s*(high(x)-low(x)) spans the candidate Perron multiplier.
    demand(series(high,I(0,right.hi)).lo>=S and all(v.lo>=u.hi for u,v in zip(low,high)),
           'threshold order')
    slopes=[[ZERO]*160 for _ in range(K+1)]
    for j in range(K+1):
        u=(K-j)*price
        expo=taylor_exp(u,52)
        demand((u*right).hi<54*S,"exponential remainder")
        expo.append(I(0,(expo[-1]*u/53/(1-u*right/54)).hi))
        v=mul(expo,p[j])
        w=mul(expo,q[j])+[ZERO]
        a=[s-j*price*r for s,r in zip(w,v,strict=True)]
        sign=(-1)**j
        accumulate(lower,mul(v,poly(low,j)),sign)
        accumulate(upper,mul(v,poly(high,j)),sign)
        for k in range(j+1):
            u=mul(a,mul(poly(low,j-k),poly(high,k)))
            for i in range(k,K-j+k+1):
                fac=sign*ONE*comb(j,k)*comb(K-j,i-k)/comb(K,i)
                accumulate(slopes[i],u,fac)
    span=I(0,right.hi)
    def proof(row):
        margin,n=positive(row,span)
        return dict(lower=fmt(margin),n=n)
    demand(lower[0].lo<=0<=lower[0].hi and upper[0].lo<=0<=upper[0].hi,"D(0)")
    floor=proof(lower[1:])
    cap=proof([-v for v in upper[1:]])
    signs=[]
    span=I(left.lo,right.hi)
    for row in slopes:
        signs.append(proof(row))
    return dict(beta=b.pair(),x=span.pair(),p1_bound=fmt(budget),
                lo=[a.pair() for a in low],hi=[a.pair() for a in high],
                floor=floor,cap=cap,bernstein=signs)


def run(folder,band,fold):
    anchor=verified(fold)
    m=1/(16*pt(COUPLING)*pt(COUPLING))
    demand(verified(band)["passed"] and box(anchor["delta"]).hi<pt(DELTA).lo
           and box(anchor["constants"]["alpha"]).hi<m.lo,"below onset in the thermal band")
    out={}
    for T,anchors in ((".16",[(".0375",".17"),(".031",".195"),(".025",".25"),("0",".532")]),
                     (".214",[("0",".532")])):
        f=Fredholm(folder,DELTA,T,jets=0)
        x=ZERO
        out[T]=[]
        for c,limit in anchors:
            print(T,c,limit,flush=True)
            y=pt(limit)
            proof=certify(f,m,[ONE,pt(c)],[ONE,pt(".133")],x,y)
            out[T].append(proof)
            x=y
        demand((16*m*m*x).lo>S,"norm extension")
    return dict(**provenance(SOURCES,[*inputs(folder,"weak",8),band,fold]),
                passed=True,g=COUPLING,delta=DELTA,cost=m.pair(),samples=out,
                scope="Strict D_x>0 for all x>=0 at each specified temperature.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for k in ("input","band","fold","output"):
        cli.add_argument("--"+k,type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve(),args.band.resolve(),args.fold.resolve()))
