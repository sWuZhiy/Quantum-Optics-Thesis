"""Taylor coefficients of det S(exp(x w))/x at the continuous window."""
import argparse
import gzip
import json
from math import factorial
from pathlib import Path

from ft_tc_crossing_roots_channeltrace import GRID,K,STEPS,DEN,BASE,sources
from ft_tc_crossing_roots_continuous import G,SUPPORT
from ft_tc_crossing_roots_schur import (I,S,ONE,ZERO,INPUT,pt,demand,roots,
        transform,power_eval)
from ft_tc_global import P,sym,times
from ft_tc_scale_field import provenance

HERE=INPUT.parent/"channel"
ORDER=7
N=16
MID=(I(SUPPORT.lo).inv()+I(SUPPORT.hi).inv())/2
HALF=(I(SUPPORT.lo).inv()-I(SUPPORT.hi).inv())/2
KREF=1/(16*G*G)
D0=pt(".05")
STEP=pt("5e-7")
INDEX=[(p,i) for p in range(K) for i in range(p+2)]
CODE=("crossing_roots_channeltrace","crossing_roots_trace","crossing_roots_channelnodes",
      "crossing_roots_continuous","crossing_roots_schur","crossing_roots_cold",
      "crossing_roots_warm","rectangle_nodes","rectangle","global","enclosure",
      "scale_field","global_report","open_trace")


def data_file(z):
    return HERE/str(z)/"terms.json.gz"


def read(z):
    data=json.loads(gzip.decompress(data_file(z).read_bytes()))
    demand((data["hashes"],data["J"],data["omega"],data["scale_digits"],data["den"],
            data["degree"],data["depth"],data["base"],data["grid"],data["seed"])==
           (sources(),"-0.2","1",60,DEN,K,STEPS,BASE,z,None),"channel source")
    vals=data["values"]
    demand(len(vals)==21 and all(len(row)==STEPS+1 and all(len(t)==K+1 for t in row)
           for row in vals),"moment shape")
    return [list(zip(*row)) for row in vals]


def trace(beta,v):
    lo,hi=v[-1]
    b,c=beta.lo,beta.hi
    for p in range(STEPS,0,-1):
        a,d=v[p-1]
        lo=a+lo*(b if lo>=0 else c)//(p*S)
        hi=d-(-hi*(c if hi>=0 else b)//(p*S))
    return I(lo-1,hi+1)


def row(beta,d,data):
    demand(0<beta.lo and 54*beta.hi<250*S and
           STEPS==180 and 256*25**181*S<factorial(181),"channel trace tail")
    u,v=[(beta*(pt(".2")+s*d/2)).exp() for s in (1,-1)]
    w=(-beta*pt(".2")).exp()
    inv=2/(u+v+((u-v)*(u-v)+4*w*w).sqrt())
    a=sym(*[P([t*inv]+[ZERO]*(K+1)) for t in (u,w,v)])
    spec,blocks=[a],[a]
    q=inv
    for n in range(1,ORDER+1):
        q=q*inv
        g=sym(*[P([trace(beta,col)*q for col in data[3*(n-1)+i]]+[ZERO])
                for i in range(3)])
        products=[times(blocks[i],spec[n-1-i]) for i in range(n)]
        m=[[(g[j][l]-sum(v[j][l] for v in products)).exact_zeros(n)
            for l in (0,1)] for j in (0,1)]
        spec.append(g)
        blocks.append(m)
    wide=P([ZERO]*(K+2))
    c=[wide+1]+[wide]*(2*ORDER+2)
    values=[]
    for i,v in enumerate(blocks,1):
        z=-i*beta*KREF
        p=[ONE]
        for s in range(1,K+1):
            p.append(p[-1]*z/s)
        a,b,d=[P(p+[ZERO])*m for m in (v[0][0],v[0][1],v[1][1])]
        c[i]=c[i]-a-d
        values.append((a,b,d))
    for i,(a,b,_) in enumerate(values,1):
        for j,(_,m,n) in enumerate(values,1):
            c[i+j]=c[i+j]+a*n-b*m
    demand(not sum(v.t[0] for v in c).sign(),"zero constant")
    return [sum(t.t[p+1-i]*(j**i) for j,t in enumerate(c))/factorial(i)
            for p,i in INDEX]


def run(out):
    demand(not out.exists(),"output exists")
    rows=[]
    for z in GRID:
        vals=read(z)
        data=transform([row(MID+HALF*b,D0+STEP*z,vals) for b in roots(N)])
        rows.append([[[v.lo,v.hi] for v in r] for r in data])
    obj=dict(**provenance(CODE,[data_file(z) for z in GRID]),
             N=N,K=K,grid=list(GRID),rows=rows)
    out.write_bytes(gzip.compress(json.dumps(obj,separators=(",",":")).encode(),mtime=0))


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    run(cli.parse_args().output)
