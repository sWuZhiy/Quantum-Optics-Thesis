"""Open-segment integer traces in h, for a fixed-coupling Schur test.

J=-.2, Delta=.04, sigma=+/-1, x=h^2. No floating-point sign decisions.
The closed-walk packing is adapted from ft_tc_deep_trace (periodic chains).
"""
import argparse
from array import array
import gzip
import hashlib
import json
from pathlib import Path
import platform

BASE = "a45f41dfe9b1105a43522dcf8dd4f56da04bcb69"
K = 21
STEPS = 200
S = 10**60
ENDS = ((-1,-1),(-1,1),(1,1))


def check(ok,reason):
    if not ok:
        raise ArithmeticError(reason)


def graph(n,k,ends):
    check(1 <= n <= 8 and ends in ENDS,"segment")
    dim = 1<<n
    index = array("i",[-1])*(dim*dim)
    pairs,diag,u = [],[],[]
    mirror = [int(format(i,f"0{n}b")[::-1],2) if ends[0]==ends[1]
              else i for i in range(dim)]
    size = 0
    for a in range(dim):
        spins = tuple(2*((a>>i)&1)-1 for i in range(n))
        path = (ends[0],*spins,ends[1])
        u.append(20*sum(l*r for l,r in zip(path,path[1:]))-2*sum(spins)-sum(ends))
        for b in range(a,dim):
            dist = (a^b).bit_count()
            if dist>k or index[(a<<n)+b]>=0:
                continue
            for x,y in ((a,b),(mirror[a],mirror[b])):
                index[(x<<n)+y] = index[(y<<n)+x] = size
            if a==b:
                diag.append((size,1+int(mirror[a]!=a)))
            pairs.append((a,b,dist))
            size += k+1-dist
    check(sum(t for _,t in diag)==dim,"diagonal")
    check(max(map(abs,u))+n*50<=600,"absolute row bound")
    rows = []
    for a,b,d in pairs:
        same,lower = [],[]
        for j in range(n):
            w = a^(1<<j)
            e = (w^b).bit_count()
            h = index[(w<<n)+b]
            if e<d:
                check(h>=0,"missing state")
                same.append(h)
            elif d<k:
                check(h>=0,"missing state")
                lower.append(h-1)
        for r in range(k+1-d):
            links = [h+r for h in (same+lower if r else same)]
            rows.append((u[a],*links,*([-1]*(8-len(links)))))
    check(len(rows)==size,"dimension")
    return rows,diag


def advance(v,rows):
    y = [u*v[i]+50*(v[a]+v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[h])
         for i,(u,a,b,c,d,e,f,g,h) in enumerate(rows)]
    y.append(0)
    return y


def calculate(n,edge):
    ends=ENDS[edge]
    rows,diag=graph(n,K,ends)
    v=[0]*(len(rows)+1)
    for i,_ in diag:
        v[i]=1
    vals=[]
    den=1
    for p in range(STEPS+1):
        if p:
            v=advance(v,rows)
            den*=100
        row=[]
        for j in range(K+1):
            num=sum(v[i+j]*count for i,count in diag)*S
            row.append([num//den,-(-num//den)])
        vals.append(row)
    src=Path(__file__)
    return dict(base=BASE,seed=None,J="-0.2",omega="1",delta=".04",order=K,n=n,ends=ends,
                depth=STEPS,scale_digits=60,rows=len(rows),python=platform.python_version(),
                hashes={"code/src/"+src.name:hashlib.sha256(src.read_bytes()).hexdigest()},
                values=vals)


def run(out,edge,lo,hi):
    check(0<=edge<3 and 1<=lo<=hi<=8,"task")
    out.mkdir(exist_ok=False,parents=True)
    for n in range(lo,hi+1):
        obj=calculate(n,edge)
        data=json.dumps(obj,separators=(",",":")).encode()
        (out/f"{n}-{edge}.json.gz").write_bytes(gzip.compress(data,mtime=0))
        (out/"status.txt").write_text(f"{n}/{hi}\n",encoding="ascii")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--edge",type=int,required=True)
    cli.add_argument("--lo",type=int,required=True)
    cli.add_argument("--hi",type=int,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    run(args.output,args.edge,args.lo,args.hi)
