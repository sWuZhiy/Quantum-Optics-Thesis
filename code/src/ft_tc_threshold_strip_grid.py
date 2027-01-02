"""Continuous beta,delta enclosure of pressure coefficients below Delta=.38."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

from ft_tc_descent_nodes import (CODE,SOURCE,inputs,elementary,zero,power,pm,pt,
                                 I,S,ONE,ZERO,exp,tail,roots,columns,centre,ROOT,
                                 fmt,provenance,sha,demand,write,NB,ND,ORDER,B,W)
from ft_tc_descent_tables import transform,dct,J,MODULES

BASE = ROOT/"results/runs/2027-01-02-ft-tc-threshold/strip"
D,U = pt(".375"),pt(".005")
LEFT,RIGHT = pt(".37"),pt(".38")
SOURCES = (*MODULES,"threshold_strip_grid")


@lru_cache(128)
def errors(n,top):
    """beta <= top <= beta+1, |delta-.4|/2 <= .015."""
    z = ONE*top*n
    norm = exp(-(z-n)*pt(".385"))
    field = exp(z*pt(".015"))*tail(z*pt(".015"),19)
    tr = power(1+exp(-(top-1)*pt(".4")),n)
    return [(1<<n)*power(z/2,2*k)*norm*tail(z*pt(".415"),169-2*k)/factorial(2*k)
            +tr*field*power(5*z/8,k)/factorial(k) for k in range(ORDER+1)]


def ring(n,b,dc,lam,rho):
    den = power(lam,n)
    vals = []
    u = b/5
    factor = ONE
    for k,(poly,err) in enumerate(zip(columns(n,dc),errors(n,(b.hi+S-1)//S),strict=True)):
        l,h = poly[-1]
        for i,(p,q) in enumerate(reversed(poly[:-1])):
            m = (168-i)*S
            l = p+l*(u.lo if l>=0 else u.hi)//m
            h = q-(-h*(u.hi if h>=0 else u.lo)//m)
        vals.append((I(l,h)*factor/den+pm(err))*I(S-12800,S+12800))
        factor = factor*b*b/(4*(2*k+1)*(2*k+2))
    exact = 1+power(rho,n)
    demand(vals[0].lo<=exact.hi and exact.lo<=vals[0].hi,"constant moment")
    vals[0] = exact
    return [vals]


def sample(b,d):
    demand(LEFT.lo<=d.lo and d.hi<=RIGHT.hi and 4*S<=b.lo<=b.hi<=13*S,"domain")
    dc = centre(d)
    demand((d-I(dc.numerator*S//dc.denominator)).mag()<100,"rational midpoint")
    lam,rho = zero(b,d)
    z = [ring(n,b,dc,lam,rho) for n in range(1,9)]
    e = elementary(z,rho,0,ORDER)
    return [[[v.lo,v.hi] for v in row[0]] for row in e[1:]]


def run(dest):
    files = inputs(SOURCE,"strong",8)
    info = provenance(SOURCES,files)
    dest.parent.mkdir(exist_ok=True,parents=True)
    target = dest.with_suffix(".jsonl.gz")
    demand(not dest.exists() and not target.exists(),"new table")
    h = sha256()
    table = []
    for j,y in enumerate(roots(ND)):
        d = D+U*y
        vals = []
        for u in roots(NB):
            b = B+W*u
            node = sample(b,d)
            h.update(json.dumps(node,separators=(",",":")).encode("ascii"))
            vals.append(transform(b,d,node))
        table.append([v for line in dct(vals,NB) for v in line])
        print(j,flush=True)
    polys = list(dct(table,ND))
    with target.open("xb") as raw,gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0) as out:
        for k in range(0,len(polys),NB):
            row = [[[v.lo,v.hi] for v in col] for col in polys[k:k+NB]]
            out.write((json.dumps(row,separators=(",",":"))+"\n").encode("ascii"))
    demand(info==provenance(SOURCES,files),"source drift")
    return dict(**info,passed=True,threads=1,nodes=[NB,ND],price_order=J,
                beta=(B+W*I(-S,S)).pair(),delta=(D+U*I(-S,S)).pair(),
                raw_nodes=h.hexdigest(),payload=sha(target))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    f=p.parse_args().output
    write(f,run(f))
