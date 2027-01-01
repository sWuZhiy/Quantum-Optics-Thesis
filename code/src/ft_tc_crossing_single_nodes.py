"""Elementary coefficients at inverse-temperature Chebyshev roots."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import platform

from ft_tc_rectangle_nodes import roots,MODULES
from ft_tc_crossing_fredholm import (
    I,pt,mid,fmt,Fredholm,SOURCES,inputs,demand,BASE,sha
)

FILES=tuple(dict.fromkeys((*MODULES,*SOURCES,"crossing_single_nodes")))
N=32
WIDTH=pt(".25")
DELTA=pt(".04482")
PRICE=1/(16*pt(".427")*pt(".427"))


def center(index):
    demand(0<=index<8,"temperature index")
    return pt("2.5")+2*index*WIDTH


def node(folder,beta):
    temp=1/beta
    z=Fredholm(folder,fmt(DELTA.lo),fmt(mid(temp).lo),jets=0,
                domain=(temp,DELTA))
    return [[[v.lo,v.hi] for v in r[0]] for r in z.e]


def hashes(folder):
    return {**{str(p.parent.name)+"/"+p.name:sha(p) for p in inputs(folder,"weak",8)},
            **{n:sha(Path(__file__).with_name("ft_tc_"+n+".py")) for n in FILES}}


def run(i,folder,out):
    out.mkdir(exist_ok=False,parents=True)
    ready=out/"status.txt"
    for t in (i,i+4):
        rows=[]
        for j,x in enumerate(roots(N)):
            rows.append(node(folder,center(t)+WIDTH*x))
            ready.write_text(f"{t} {j+1}/{N}",encoding="ascii")
        key=dict(base=BASE,seed=None,J="-0.2",omega="1",delta=DELTA.pair(),index=t,
                 centre=center(t).pair(),radius=WIDTH.pair(),nodes=N,degree=26,
                 python=platform.python_version(),hashes=hashes(folder),values=rows)
        buf=json.dumps(key,separators=(",",":")).encode("ascii")
        (out/f"{t}.json.gz").write_bytes(gzip.compress(buf,mtime=0))
    ready.write_text("complete",encoding="ascii")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--id",type=int,required=True,choices=range(4))
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    run(args.id,args.input,args.output/str(args.id))
