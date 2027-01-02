"""Raw anchors below 0.398, built from a shared integer moment table."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import gzip
import json
from math import factorial
from pathlib import Path

from ft_tc_crossing_strip_low_grid import SPEC as OLD, MODULES, TAGS
from ft_tc_strong_window_nodes import (DEN, DEPTH, XMAX, ZERO, ONE, I, S,
    point, P, roots, sym, times, fields, power, provenance, demand, characteristic)
from ft_tc_global_report import write

CODE = (*MODULES, "excess_outer_grid")
LEFT = "0.3975"


@lru_cache(maxsize=24)
def columns(label, n, ends, degree):
    """Use 1/4000 energy units. No shift is needed at depth 340."""
    d = F(label)
    diag = []
    for state in range(1<<n):
        seq = [(state>>i)&1 for i in range(n)]
        line = [ends[0],*seq,ends[1]] if ends else [*seq,seq[0]]
        occ = sum(seq)+(F(sum(ends),2) if ends else 0)
        e = d*occ + F(2,5)*sum(x!=y for x,y in zip(line,line[1:]))
        demand(0<=e<=F("2.4") and (DEN*e).denominator==1,"energy")
        diag.append(-int(DEN*e))
    moments, det = characteristic(diag,DEN//2,n)
    seq = [(k,j,-x) for k,r in enumerate(det) if k for j,x in enumerate(r) if x]
    for i in range(len(moments),DEPTH+1):
        row = [0]*min(degree,i//2+1)
        for k,j,x in seq:
            for h,v in enumerate(moments[i-k][:len(row)-j],j):
                row[h] += v*x
        moments.append(row)
    den = [DEN**j for j in range(DEPTH+1)]
    return [[(r[k]*S//u,-(-r[k]*S//u)) for r,u in zip(moments[2*k:],den[2*k:])]
            for k in range(degree)]


def segment(spec,beta,n,ends=None,extra=0):
    demand(0<beta.lo<=beta.hi<=17*S and 1<=n<=3 and
           16*67**(DEPTH+1)*S<factorial(DEPTH+1) and DEPTH>=134,"Taylor tail")
    k = spec.degree+extra
    terms = []
    factor = ONE
    for j,line in enumerate(columns(spec.label,n,ends,k)):
        a,b = line[-1]
        for i,(l,r) in enumerate(reversed(line[:-1])):
            div = (DEPTH-i)*S
            a = l + a*(beta.lo if a>=0 else beta.hi)//div
            b = r - (-b*(beta.hi if b>=0 else beta.lo)//div)
        c = I(a,b)*factor + I(-1,1)
        demand(c.hi>=0,"positive trace")
        terms.append(I(max(0,c.lo),c.hi))
        factor = factor*beta*beta/((2*j+1)*(2*j+2))
    arg = n*beta/2
    ratio = arg*arg*XMAX/((2*k+1)*(2*k+2))
    demand(ratio.hi<S,"Dyson tail")
    loss = (1<<n)*power(arg,2*k)/factorial(2*k)/(1-ratio)
    return P([*terms,I(0,loss.hi)])


def node(spec,i):
    mid,r = spec.geometry()
    b = mid+r*roots(spec.n)[i]
    d = point(spec.label)
    w,v = (-b*(point(".4")+d/2)).exp(),(-b*d).exp()
    disc = ((1-v)*(1-v)+4*w*w).sqrt()
    u = 2/(1+v+disc)
    gap = disc*u
    x = P([ZERO,ONE]+[ZERO]*(spec.degree-1))
    A = sym(*[x*0+a*u for a in (ONE,w,v)])
    top = (segment(spec,b,2,None,1)-2*(segment(spec,b,1,(0,0),1)+segment(spec,b,1,(1,1),1))
           +1+2*w*w+v*v)
    dyn = (top*(u*u)).exact_zeros(2)
    total,active = [A],[A]
    for n in range(1,4):
        m = sym(*[segment(spec,b,n,e)*power(u,n+1) for e in ((0,0),(0,1),(1,1))])
        removed = [times(active[j],total[n-j-1]) for j in range(n)]
        active.append([[(m[i][j]-sum(t[i][j] for t in removed)).exact_zeros(n)
                        for j in range(2)] for i in range(2)])
        total.append(m)
    z = sum((A[i][j].t[0]+(gap-1 if i==j else 0))*active[1][i][j].t[1]
            for i in range(2) for j in range(2))/gap
    row = dict(z=z,x=x,u=P(dyn.t[1:]),m=active,ring=segment(spec,b,3)*power(u,3),gap=gap)
    polys,z,f = fields(row,b,b*point(".24"),b*point(".19"),False)
    return [[v.lo,v.hi] for v in [v for key in TAGS for v in polys[key].t]+[z,f]]


def run(folder, label=LEFT):
    spec = OLD._replace(label=label)
    folder.mkdir(parents=True,exist_ok=True)
    path = folder/"nodes.json.gz"
    status = folder/"grid.json"
    demand(not path.exists() and not status.exists(),"preserve previous run")
    before = provenance(CODE)
    with gzip.open(path,"xt",encoding="ascii",compresslevel=5) as stream:
        for i in range(spec.n):
            stream.write(json.dumps([i,node(spec,i)],separators=(",",":"))+"\n")
            if i%32==0:
                print(i,spec.n,flush=True)
    info = provenance(CODE,[path])
    demand(all(info["hashes"][k]==h for k,h in before["hashes"].items()),"source drift")
    write(status,dict(**info,spec=spec._asdict(),scale=S,depth=DEPTH,passed=True))


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--label",default=LEFT)
    args = cli.parse_args()
    run(args.output.resolve(),args.label)
