"""Periodic integer traces in h, for a fixed-coupling Schur test.

J=-.2, Delta=.04 or .05, sigma=+/-1, x=h^2. No floating-point sign decisions.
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
K = 58
STEPS = 400
S = 10**85
DEN = 200


def check(ok,reason):
    if not ok:
        raise ArithmeticError(reason)


def graph(n,k,z):
    """Dense integer orbit addresses. A cell only stores returnable powers."""
    dim = 1<<n
    mask = dim-1
    def rotate(a):
        return ((a<<1)&mask) | (a>>(n-1))
    def images(a):
        b = int(format(a,f"0{n}b")[::-1],2)
        for _ in range(n):
            yield a
            yield b
            a,b = rotate(a),rotate(b)
    perm = [tuple(images(i)) for i in range(dim)]
    index = array("i",[-1])*(dim*dim)
    pairs,diag = [],[]
    size = 0
    for a in range(dim):
        for b in range(a,dim):
            dist = (a^b).bit_count()
            if dist>k or index[(a<<n)+b]>=0:
                continue
            for x,y in zip(perm[a],perm[b]):
                index[(x<<n)+y] = index[(y<<n)+x] = size
            if a==b:
                diag.append((size,len(set(perm[a]))))
            pairs.append((a,b,dist))
            size += k+1-dist
    check(sum(t for _,t in diag)==dim,"diagonal")
    u = [40*(n-2*(i^rotate(i)).bit_count())-z*(2*i.bit_count()-n) for i in range(dim)]
    check(max(map(abs,u))<=360,"row bound")
    rows = []
    for a,b,d in pairs:
        same,lower = [],[]
        for j in range(n):
            w = a^(1<<j)
            e = (w^b).bit_count()
            h = index[(w<<n)+b]
            if e<d:
                check(h>=0,"missing orbit")
                same.append(h)
            elif d<k:
                check(h>=0,"missing orbit")
                lower.append(h-1)
        for r in range(k+1-d):
            links = [h+r for h in (same+lower if r else same)]
            rows.append((u[a],*links,*([-1]*(8-len(links)))))
    check(len(rows)==size,"dimension")
    return rows,diag


def advance(v,rows):
    y = [u*v[i]+100*(v[a]+v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[h])
         for i,(u,a,b,c,d,e,f,g,h) in enumerate(rows)]
    y.append(0)
    return y


def calculate(z,out):
    check(z in (4,5),"Delta")
    n=8
    rows,diag=graph(n,K,z)
    v=[0]*(len(rows)+1)
    for i,_ in diag:
        v[i]=1
    vals=[]
    den=1
    for p in range(STEPS+1):
        if p:
            v=advance(v,rows)
            den*=DEN
        row=[]
        for j in range(K+1):
            num=sum(v[i+j]*count for i,count in diag)*S
            row.append([num//den,-(-num//den)])
        vals.append(row)
        if p%10==0:
            (out/"status.txt").write_text(f"{p}/{STEPS}",encoding="ascii")
    src=Path(__file__)
    return dict(base=BASE,seed=None,J="-0.2",omega="1",delta=f".0{z}",order=K,n=n,
                depth=STEPS,scale_digits=85,rows=len(rows),python=platform.python_version(),
                hashes={"code/src/"+src.name:hashlib.sha256(src.read_bytes()).hexdigest()},
                values=vals)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--z",type=int,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    args.output.mkdir(exist_ok=False,parents=True)
    obj=calculate(args.z,args.output)
    data=json.dumps(obj,separators=(",",":")).encode()
    (args.output/"periodic.json.gz").write_bytes(gzip.compress(data,mtime=0))
