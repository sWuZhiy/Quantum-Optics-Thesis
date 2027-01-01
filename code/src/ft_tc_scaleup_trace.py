"""Outward moments of ferromagnetic rings for the wider-field certificate.

The integer arithmetic has no floating point or temperature truncation.
Only closed paths through order h^(2k) are retained.
"""
import argparse
import hashlib
import json
from math import factorial
from pathlib import Path
import platform
import time

from ft_tc_deep_trace import graph, check, S

BASE = "012d6d373903a877e8312bd5668531dc5ca9962d"
JOBS = {("0.3",n):60 if n==6 else 40 for n in (6,8,9,10,11)}
DEPTH = 220
DEN = 20


def advance(v,rows):
    y = [u*v[i]+10*(v[a]+v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[h]+v[j]+v[k]+v[l]+v[m])
         for i,(u,a,b,c,d,e,f,g,h,j,k,l,m) in enumerate(rows)]
    y.append(0)
    return y


def matrix(n,k,label):
    check(label=="0.3","delta")
    rows,diag = graph(n,k,6000)
    check(all(row[0]%2000==0 for row in rows),"integer scaling")
    rows = [(row[0]//2000,*row[1:]) for row in rows]
    check(6*(max(abs(row[0]) for row in rows)+(16 if n==6 else 10)*n)<=57*DEN,
          "row bound")
    return rows,diag


def calculate(label,n):
    start = time.perf_counter()
    k = JOBS[label,n]
    check(DEPTH==220 and 2**12*57**221*10**30<factorial(221),"tail")
    rows,diag = matrix(n,k,label)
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
            print(p,DEPTH,round(time.perf_counter()-start,2),flush=True)
    files = [Path(__file__),Path(__file__).with_name("ft_tc_deep_trace.py")]
    return dict(base=BASE,seed=None,J="-0.2",omega="1",delta=label,order=k,n=n,
                degree=DEPTH,scale_digits=60,rows=len(rows),python=platform.python_version(),
                hashes={"code/src/"+src.name:hashlib.sha256(src.read_bytes()).hexdigest()
                        for src in files},values=vals)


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
