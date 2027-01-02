"""Nine longitudinal anchors for 0 < beta <= 16/3 and 0.390 <= Delta <= 0.398."""
import argparse
import gzip
import json
from math import factorial
from pathlib import Path

from ft_tc_crossing_strip_hot import (SOURCES, DEGREE, TAGS, S, ONE, ZERO, P, roots,
    sym, times, power, trace, point, fields, demand, panels)
from ft_tc_scale_field import provenance
from ft_tc_global_report import write
from ft_tc_enclosure import fmt

MODULES = (*SOURCES,"excess_outer_heatgrid")
NODES = tuple(range(-4,5))
D0 = point(".394")
STEP = point(".001")


def groups():
    old = panels()
    return [[s._replace(label=fmt((D0+i*STEP).lo)) for i in NODES] for s in (old[0],old[-1])]


def node(spec,i):
    center,r = spec.geometry()
    b = center+r*roots(spec.n)[i]
    hscale = point("3") if spec.mode=="hot" else b
    demand(any(spec in g for g in groups()) and 0<b.lo<=b.hi<=point("5.34").lo and
           hscale.hi<=point("5.34").lo and DEGREE==180 and
           16*21**181*S<factorial(181),"Taylor budget")
    d = point(spec.label)
    w,v = (-b*(point(".4")+d/2)).exp(),(-b*d).exp()
    disc = ((1-v)*(1-v)+4*w*w).sqrt()
    u = 2/(1+v+disc)
    gap = disc*u
    x = P([ZERO,ONE]+[ZERO]*(spec.degree-1))
    A = sym(*[x*0+a*u for a in (ONE,w,v)])
    def segment(n,i=None,j=None,extra=0):
        return trace(spec,b,hscale,n,(i,j) if i is not None else None,extra)
    top = segment(2,extra=1)-2*(segment(1,0,0,1)+segment(1,1,1,1))+1+2*w*w+v*v
    dyn = (top*(u*u)).exact_zeros(2)
    total,active = [A],[A]
    for n in range(1,4):
        m = sym(*[segment(n,i,j)*power(u,n+1) for i,j in ((0,0),(0,1),(1,1))])
        removed = [times(active[j],total[n-j-1]) for j in range(n)]
        active.append([[(m[i][j]-sum(t[i][j] for t in removed)).exact_zeros(n)
                        for j in range(2)] for i in range(2)])
        total.append(m)
    z = sum((A[i][j].t[0]+(gap-1 if i==j else 0))*active[1][i][j].t[1]
            for i in range(2) for j in range(2))/gap
    row = dict(z=z,x=x,u=P(dyn.t[1:]),m=active,ring=segment(3)*power(u,3),gap=gap)
    polys,z,f = fields(row,b,point("1.35"),point(".65"),False)
    values = [v for key in TAGS for v in polys[key].t]+[z,f]
    return [[v.lo,v.hi] for v in values]


def run(folder):
    info = provenance(MODULES)
    path = folder/"heat.jsonl.gz"
    meta = folder/"heatgrid.json"
    demand(not path.exists() and not meta.exists(),"preserve earlier results")
    folder.mkdir(exist_ok=True,parents=True)
    specs = groups()
    total = 0
    with gzip.open(path,"xt",encoding="ascii",newline="\n",compresslevel=4) as stream:
        for i,group in enumerate(specs):
            for j,spec in enumerate(group):
                for k in range(spec.n):
                    stream.write(json.dumps([i,j,k,node(spec,k)],separators=(",",":"))+"\n")
                    total += 1
                print(spec.label,spec.mode,total,flush=True)
    result = provenance(MODULES,[path])
    demand(all(result["hashes"][k]==v for k,v in info["hashes"].items()),"source drift")
    write(meta,dict(**result,passed=True,complete=total,scale=S,degree=DEGREE,
                    settings=[[s._asdict() for s in g] for g in specs]))


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    run(cli.parse_args().output.resolve())
