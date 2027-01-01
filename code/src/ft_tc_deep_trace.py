"""Integer field moments for longer rings. Standalone, bounded worker jobs."""
import argparse
from array import array
import hashlib
import json
from math import factorial
from pathlib import Path
import platform
import time

BASE = "894047b30871cb483e2f4f82dd1d74f0be1a599a"
S = 10**60
JOBS = {("0.40005",10):9, ("0.40005",11):10, ("0.40005",12):10,
        ("0.4001",10):9, ("0.4001",11):9}
DEPTH = 330
DEN = 40000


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
    u = [8000*(n-2*(i^rotate(i)).bit_count())-z*(2*i.bit_count()-n) for i in range(dim)]
    check((max(map(abs,u))+n*1250)*100<=58*9*DEN,"row bound")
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
            rows.append((u[a],*links,*([-1]*(12-len(links)))))
    check(len(rows)==size,"dimension")
    return rows,diag


def advance(v,rows):
    # -1 always indexes the appended zero. Padded slots also cover n=10,11.
    y = [u*v[i]+20000*(v[a]+v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[h]+v[j]+v[k]+v[l]+v[m])
         for i,(u,a,b,c,d,e,f,g,h,j,k,l,m) in enumerate(rows)]
    y.append(0)
    return y


def calculate(label,n):
    stamp = time.perf_counter()
    k = JOBS[label,n]
    check(DEPTH==330 and 2**93*58**331*S<factorial(331),"tail")
    rows,diag = graph(n,k,8001 if label=="0.40005" else 8002)
    v = [0]*(len(rows)+1)
    for i,_ in diag:
        v[i]=1
    vals = []
    den = 1
    for p in range(DEPTH+1):
        if p:
            v = advance(v,rows)
            den *= DEN
        row = []
        for j in range(k+1):
            num = sum(v[i+j]*count for i,count in diag)*S
            row.append([num//den,-(-num//den)])
        vals.append(row)
        if p%10==0:
            print(p,DEPTH,round(time.perf_counter()-stamp,2),flush=True)
    src = Path(__file__)
    return dict(base=BASE,seed=None,J="-0.2",omega="1",delta=label,order=k,n=n,
                degree=DEPTH,scale_digits=60,rows=len(rows),python=platform.python_version(),
                hashes={"code/src/"+src.name:hashlib.sha256(src.read_bytes()).hexdigest()},
                values=vals)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--delta",required=True)
    parser.add_argument("--n",required=True,type=int)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data = calculate(args.delta,args.n)
    args.output.parent.mkdir(exist_ok=True,parents=True)
    with args.output.open("x",encoding="utf-8",newline="\n") as f:
        json.dump(data,f,separators=(",",":"))
        f.write("\n")
