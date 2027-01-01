"""Reusable three-moment thermal nodes for global field exclusion."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import platform

from ft_tc_global import ingredients,I,S,scaled,demand
from ft_tc_rectangle_nodes import roots,MODULES

BASE="a45f41dfe9b1105a43522dcf8dd4f56da04bcb69"
CODE=(*MODULES,"crossing_roots_nodes")
N=32
BREAKS=("2.5","3.3","4.1","4.56","4.89","5.6","6.0","6.6","7.15")


def axes(i):
    a,b=map(scaled,BREAKS[i:i+2])
    return I((a+b)//2),I((b-a)//2)


def generate(beta,d):
    z=ingredients(1/beta,d,40)
    data=[f for m in z["m"] for f in (m[0][0],m[0][1],m[1][1])]+[z["xv"]]
    return [[v.lo,v.hi] for f in data for v in f.t]


def sources():
    files=[Path(__file__).with_name("ft_tc_"+name+".py") for name in CODE]
    return {"code/src/"+p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}


def run(i,out):
    demand(0<=i<len(BREAKS)-1,"panel")
    out.mkdir(exist_ok=False,parents=True)
    b,r=axes(i)
    for k,d in enumerate((I(scaled(".04")),I(scaled(".05")))):
        rows=[]
        for j,node in enumerate(roots(N)):
            rows.append(generate(b+r*node,d))
            (out/"status.txt").write_text(f"{k*N+j+1}/{N*2}",encoding="ascii")
        obj=dict(base=BASE,seed=None,J="-0.2",omega="1",delta=d.pair(),index=i,
                 centre=b.pair(),half=r.pair(),nodes=N,degree=40,python=platform.python_version(),
                 hashes=sources(),values=rows)
        payload=json.dumps(obj,separators=(",",":")).encode()
        (out/f"warm{k+4}.json.gz").write_bytes(gzip.compress(payload,mtime=0))


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--panel",type=int,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    run(args.panel,args.output)
