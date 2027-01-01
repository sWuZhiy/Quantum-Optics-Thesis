"""Additional integer open moments near Delta=.04 for the fold calculation."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import platform

from ft_tc_crossing_roots_trace import BASE,ENDS,K,S,STEPS,check,graph

EXTRA=(1,2,4)
DEN=4000000


def remap(n,u,z):
    # u=20*bonds-Z in the coarse graph, bonds=n+1 mod 2,
    # Z=2*sum(spins)+left+right lies in [-18,18].
    field=(20*(n+1)-u+20)%40-20
    return 40000*u-z*field


def advance(v,rows):
    y=[u*v[i]+2000000*(v[a]+v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[h])
       for i,(u,a,b,c,d,e,f,g,h) in enumerate(rows)]
    y.append(0)
    return y


def sources():
    paths=(Path(__file__),Path(__file__).with_name("ft_tc_crossing_roots_trace.py"))
    return {"code/src/"+p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def calculate(n,edge,z):
    check(z in EXTRA and edge in range(3),"task")
    rows,diag=graph(n,K,ENDS[edge])
    for i,row in enumerate(rows):
        u=remap(n,row[0],z)
        check(abs(u)+n*(DEN//2)<=6*DEN,"norm")
        rows[i]=(u,*row[1:])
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
    return dict(base=BASE,seed=None,J="-0.2",omega="1",delta=f".04000{z}",
                order=K,n=n,ends=ENDS[edge],depth=STEPS,scale_digits=60,rows=len(rows),
                python=platform.python_version(),hashes=sources(),values=vals)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--batch",type=int,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    z,edge=divmod(args.batch,10)
    args.output.mkdir(exist_ok=False,parents=True)
    for n in range(1,9):
        data=json.dumps(calculate(n,edge,z),separators=(",",":")).encode()
        (args.output/f"{n}.json.gz").write_bytes(gzip.compress(data,mtime=0))
        (args.output/"status.txt").write_text(f"{n}/8",encoding="ascii")
