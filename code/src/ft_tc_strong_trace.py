"""Outward moments of ferromagnetic rings at the stronger signals.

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

BASE = "d6bada40314991b62e0dc9ec17f395e0974ac9aa"
JOBS = {("0.3985",9):8,("0.3985",10):9,("0.3985",11):10,("0.3985",12):10,
        ("0.3995",9):8,("0.3995",10):9,("0.3995",11):9}
DEPTH = 450
DEN = 4000


def advance(v,rows):
    y = [u*v[i]+2000*(v[a]+v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[h]+v[j]+v[k]+v[l]+v[m])
         for i,(u,a,b,c,d,e,f,g,h,j,k,l,m) in enumerate(rows)]
    y.append(0)
    return y


def matrix(n,k,label):
    z = {"0.3985":797,"0.3995":799}[label]
    rows,diag = graph(n,k,10*z)
    check(all(row[0]%10==0 for row in rows),"integer scaling")
    rows = [(row[0]//10,*row[1:]) for row in rows]
    check(20*(2*max(abs(row[0]) for row in rows)+125*n)<=2*DEN*100,"absolute row bound")
    return rows,diag


def calculate(label,n):
    start = time.perf_counter()
    k = JOBS[label,n]
    check(DEPTH==450 and 2**113*100**451*S<factorial(451),"tail")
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
