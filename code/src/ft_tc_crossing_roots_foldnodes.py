"""Four longitudinal-field nodes of the truncated determinant.

A second open-trace implementation uses direct integer Horner loops,
also checking the original Delta=.04 coefficients independently.
"""
import argparse
import gzip
import json
from pathlib import Path

from ft_tc_crossing_roots_foldtrace import EXTRA,sources
from ft_tc_crossing_roots_trace import ENDS,K,BASE,STEPS
from ft_tc_crossing_roots_schur import (N,D,INPUT,HALF,MID,weighted,matrix,
                                        check_tail,poly,read,raw_files)
from ft_tc_enclosure import I,S,ZERO
from ft_tc_global import times,sym
from ft_tc_rectangle import roots,transform
from ft_tc_scale_field import provenance
from ft_tc_scaleup_field_fold import pt,demand

HOME=INPUT.parent/"fold"
CODE=("crossing_roots_foldtrace","crossing_roots_trace","crossing_roots_foldnodes",
      "crossing_roots_schur","rectangle","rectangle_nodes","global","open_trace",
      "enclosure","scaleup_field_fold","scaleup_field_witness_nodes","scale_field")


def inputs(z):
    if not z:
        return raw_files()
    return [HOME/f"{z}{e}"/f"{n}.json.gz" for n in range(1,9) for e in range(3)]


def raw(z):
    if not z:
        return {k:list(zip(*[[(u.lo,u.hi) for u in row] for row in v]))
                for k,v in read().items()}
    out={}
    for i,path in enumerate(inputs(z)):
        n,e=1+i//3,i%3
        obj=json.loads(gzip.decompress(path.read_bytes()))
        demand((obj["base"],obj["J"],obj["omega"],obj["n"],obj["ends"],obj["scale_digits"],
                obj["depth"],obj["order"],obj["delta"],obj["seed"],obj["hashes"])==
               (BASE,"-0.2","1",n,list(ENDS[e]),60,STEPS,K,f".04000{z}",None,sources()),
               "fold trace metadata")
        data=obj["values"]
        demand(len(data)==STEPS+1 and all(len(v)==K+1 for v in data),"trace shape")
        out[n,e]=list(zip(*data))
    return out


def simple(beta,v):
    lo,hi=v[-1]
    b,c=beta.lo,beta.hi
    for p in range(STEPS,0,-1):
        a,d=v[p-1]
        lo=a+lo*(b if lo>=0 else c)//(p*S)
        hi=d-(-hi*(c if hi>=0 else b)//(p*S))
    return I(lo-1,hi+1)


def at(beta,d,values):
    check_tail(beta)
    u,v=[(beta*(pt(".2")+s*d/2)).exp() for s in (1,-1)]
    w=(-beta*pt(".2")).exp()
    inv=2/(u+v+((u-v)*(u-v)+4*w*w).sqrt())
    a=sym(*[poly([v*inv]+[ZERO]*K) for v in (u,w,v)])
    spec,blocks=[a],[a]
    q=inv
    for n in range(1,9):
        q=q*inv
        g=sym(*[poly([simple(beta,row)*q for row in values[n,e]]) for e in range(3)])
        products=[times(blocks[i],spec[n-1-i]) for i in range(n)]
        m=[[(g[j][l]-sum(v[j][l] for v in products)).exact_zeros(n)
            for l in (0,1)] for j in (0,1)]
        spec.append(g)
        blocks.append(m)
    return matrix(weighted(blocks,beta))


def run(z,out):
    demand(not out.exists() and z in (0,*EXTRA),"node scope")
    d=D+pt("1e-6")*z
    data=raw(z)
    table=transform([at(MID+HALF*t,d,data) for t in roots(N)])
    obj=dict(**provenance(CODE,inputs(z)),z=z,delta=d.pair(),N=N,K=K,
             values=[[[w.lo,w.hi] for w in row] for row in table])
    out.write_bytes(gzip.compress(json.dumps(obj,separators=(",",":")).encode(),mtime=0))


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--z",type=int,required=True)
    args=cli.parse_args()
    run(args.z,args.output)
