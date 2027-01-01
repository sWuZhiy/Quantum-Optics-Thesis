"""Seven-moment open traces for the interior of the continuous windows."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import platform

from ft_tc_crossing_roots_trace import BASE,ENDS,S,check,graph

GRID=(0,1,2,4)
DEN=8000000
STEPS=180
K=11


def advance(v,rows):
    y=[u*v[i]+4000000*(v[a]+v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[h])
       for i,(u,a,b,c,d,e,f,g,h) in enumerate(rows)]
    y.append(0)
    return y


def sources():
    paths=(Path(__file__),Path(__file__).with_name("ft_tc_crossing_roots_trace.py"))
    return {"code/src/"+p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def calc(n,edge,z):
    check(z in GRID and edge in range(3) and 1<=n<=7,"task")
    rows,diag=graph(n,K,ENDS[edge])
    for i,row in enumerate(rows):
        u=row[0]
        m=(20*(n+1)-u+20)%40-20
        new=80000*u-(20000+z)*m
        check(abs(new)+n*(DEN//2)<=DEN*54//10,"norm")
        rows[i]=(new,*row[1:])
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
    return vals


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--z",type=int,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    args.output.mkdir(exist_ok=False,parents=True)
    data=dict(base=BASE,seed=None,J="-0.2",omega="1",grid=args.z,degree=K,depth=STEPS,
              den=DEN,scale_digits=60,python=platform.python_version(),hashes=sources(),values=[])
    for n in range(1,8):
        for e in range(3):
            data["values"].append(calc(n,e,args.z))
            (args.output/"status.txt").write_text(f"{len(data['values'])}/21",encoding="ascii")
    payload=json.dumps(data,separators=(",",":")).encode()
    (args.output/"terms.json.gz").write_bytes(gzip.compress(payload,mtime=0))
