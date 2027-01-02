"""Outward interpolation of two nearby normalized periodic traces for 12 <= beta <= 20."""
from fractions import Fraction as F
from pathlib import Path
import argparse
import gzip
import json
from functools import lru_cache
from math import factorial
from ft_tc_descent_frost_moments import get, PARAM, CODE, demand, write, sha, provenance
from ft_tc_crossing_fredholm import (zero, power, pm, pt, I, S, ONE, ZERO,
    exp,tail,taylor_exp,conv,SOURCES)
from ft_tc_return_tables import dct
from ft_tc_rectangle_nodes import roots

NAMES = tuple(dict.fromkeys((*CODE,*SOURCES,"return_tables","rectangle_nodes","scale_field",
                             "descent_frost_table")))
_,DEPTH,L,K = PARAM
B,W,D,U = map(pt,("16","4",".385",".005"))
NB,ND = 64,32


def columns(data,d):
    c = F(5,2)*d-1
    weights = [c.numerator**i*c.denominator**(L-i) for i in range(L+1)]
    den = c.denominator**L
    grid = [[sum(a*b for a,b in zip(v,weights))*S for v in row] for row in data]
    return [[(v[j]//den,-(-v[j]//den)) for v in grid[2*j:]] for j in range(K+1)]


@lru_cache(32)
def errors(n,j):
    b = j*ONE
    z = n*b
    norm = exp(-(z-n)*pt(".39"))
    h = exp(z*pt(".01"))*tail(z*pt(".01"),L+1)
    tr = power(1+exp(-(b-1)*pt(".4")),n)
    return [(1<<n)*power(z/2,2*k)/factorial(2*k)*norm*tail(z*pt(".41"),DEPTH+1-2*k)
            +h*tr*power(5*z/8,k)/factorial(k) for k in range(K+1)]


def trace(cols,b,n,lam,rho,z):
    data = []
    u = b/5
    factor = ONE
    for k,(poly,err) in enumerate(zip(cols,errors(n,(b.hi+S-1)//S),strict=True)):
        l,r = poly[-1]
        for i,(a,c) in enumerate(reversed(poly[:-1])):
            v = (DEPTH-i)*S
            l = a+l*(u.lo if l>=0 else u.hi)//v
            r = c-(-r*(u.hi if r>=0 else u.lo)//v)
        data.append((I(l,r)*factor/power(lam,n)+pm(err))*I(S-16000,S+16000))
        factor = factor*b*b/(4*(2*k+1)*(2*k+2))
    exact = ONE+power(rho,n)
    demand(data[0].lo<=exact.hi and exact.lo<=data[0].hi,"normal trace")
    data[0] = exact
    vals = conv(data,taylor_exp(-n*z,K),K)
    vals[0] = exact-1
    return [v/(n*b) for v in vals]


def run(folder,destination):
    source = [get(folder,n) for n in (6,7)]
    info = provenance(NAMES)
    entries = []
    for j,t in enumerate(roots(ND)):
        d = D+t*U
        dc = F((d.hi+d.lo)//2,S)
        demand((d-I(dc.numerator*S//dc.denominator)).mag()<=100,"node width")
        a,c = (columns(v,dc) for v,h in source)
        rows = []
        for i,r in enumerate(roots(NB)):
            b = B+r*W
            lam,rho = zero(b,d)
            z = b/(4*(pt(".8")+d))
            y6 = trace(a,b,6,lam,rho,z)
            y7 = trace(c,b,7,lam,rho,z)
            rows.append(y7+[v-w for v,w in zip(y6,y7,strict=True)])
        entries.append([v for row in dct(rows,NB) for v in row])
        print("strip",j,flush=True)
    table = list(dct(entries,ND))
    demand(len(table)==2*(K+1)*NB,"shape")
    destination.parent.mkdir(parents=True,exist_ok=True)
    output = destination.with_suffix(".jsonl.gz")
    with gzip.open(output,"xt",encoding="ascii",newline="\n") as out:
        for i in range(0,len(table),NB):
            lines = [[[v.lo,v.hi] for v in line] for line in table[i:i+NB]]
            out.write(json.dumps(lines,separators=(",",":"))+"\n")
    demand(info==provenance(NAMES),"source drift")
    write(destination,dict(**info,passed=True,NB=NB,ND=ND,K=K,settings=PARAM,
                           uncompressed=[h for v,h in source],payload=sha(output)))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input",required=True,type=Path)
    ap.add_argument("--output",required=True,type=Path)
    a=ap.parse_args()
    run(a.input,a.output)
