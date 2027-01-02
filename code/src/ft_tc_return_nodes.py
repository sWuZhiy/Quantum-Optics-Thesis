"""Short-ring data for an infinite-chain determinant, before interpolation."""
from fractions import Fraction as F
import argparse
import gzip
import json
from math import factorial
from pathlib import Path
from functools import lru_cache
from ft_tc_crossing_fredholm import fixed_field, tail

from ft_tc_crossing_fredholm import (SOURCES, inputs, trace, elementary, zero, power,
    pm, pt, I, S, ONE, ZERO, demand, exp, upper, fmt, Rat, sha)
from ft_tc_scale_field import ROOT, provenance, write
from ft_tc_rectangle_nodes import roots

BASE = ROOT/"results/runs/2027-01-02-ft-tc-return"
SOURCE = ROOT/"results/runs/2027-01-02-ft-tc-crossing/moments/traces"
NB, ND, ORDER = 128, 16, 22
B,W,D,U = map(pt,("10.75","5.25",".3925",".0025"))
CODE = (*SOURCES, "rectangle_nodes", "global", "sextic_box", "return_nodes")


def centre(v):
    # Short rational centres make the integer evaluation less costly.
    den = S
    return F((v.lo+v.hi)*den//(2*S),den)


@lru_cache(8)
def columns(n, dc):
    den, a = fixed_field(SOURCE,"strong",n,dc)
    # Evaluate at beta/5 with a common denominator. Horner order after
    # extracting the exact 2k powers of beta*h/2.
    return [[(row[k]*S//den, -(-row[k]*S//den)) for row in a[2*k:]]
            for k in range(ORDER+1)]


@lru_cache(400)
def errors(n,end):
    # beta in (end-1, end], 0.39 <= delta <= 0.395. Divide the
    # absolute Taylor tail by exp(n beta * .395) before summing.
    b = ONE * end
    z = b*n
    a = z*pt(".405")
    c = z/2
    norm = exp(-(z-n)*pt(".395"))
    rz = exp(z*pt(".005"))*tail(z*pt(".005"),19)
    out = []
    for k in range(ORDER+1):
        row = (1<<n)*power(c,2*k)/factorial(2*k)
        out.append(row*(norm*tail(a,169-2*k)+rz))
    return out


def at(n,b,dc,lam):
    norm = power(lam,n)
    vals = []
    u = b/5
    factor = ONE
    for k,(terms,err) in enumerate(zip(columns(n,dc),errors(n,(b.hi+S-1)//S),strict=True)):
        l,h = terms[-1]
        for j,(v,w) in enumerate(reversed(terms[:-1])):
            m = (168-j)*S
            l = v+l*(u.lo if l>=0 else u.hi)//m
            h = w-(-h*(u.hi if h>=0 else u.lo)//m)
        vals.append(I(l,h)*factor/norm+pm(err))
        factor = factor*b*b/(4*(2*k+1)*(2*k+2))
    return [vals]


def sample(b,d):
    lam,rho = zero(b,d)
    dc = centre(d)
    demand((d-I(dc.numerator*S//dc.denominator)).mag()<100, "delta roundoff")
    # Enclose the entire d node, using |exp(delta correction)-1| <=
    # 2 * 8 * beta * radius / 2 in the positive flip representation.
    z = [at(n,b,dc,lam) for n in range(1,9)]
    for row in z:
        row[0] = [v*I(S-12800,S+12800) for v in row[0]]
    e = elementary(z,rho,0,ORDER)
    return [[[v.lo,v.hi] for v in row[0]] for row in e[1:]]


def run(folder):
    files = inputs(SOURCE,"strong",8)
    info = provenance(CODE,files)
    folder.mkdir(parents=True,exist_ok=True)
    name = folder/"nodes.jsonl.gz"
    with gzip.open(name,"xt",encoding="ascii",newline="\n") as out:
        for j,y in enumerate(roots(ND)):
            print("d",j,flush=True)
            for i,t in enumerate(roots(NB)):
                data = sample(B+W*t,D+U*y)
                out.write(json.dumps([j,i,data],separators=(",",":"))+"\n")
    demand(info==provenance(CODE,files),"input drift")
    write(folder/"nodes.json",dict(**info,passed=True,NB=NB,ND=ND,K=ORDER,
        delta=(D+U*I(-S,S)).pair(),beta=(B+W*I(-S,S)).pair(),payload=sha(name)))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    run(parser.parse_args().output)
