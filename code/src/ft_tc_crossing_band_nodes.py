"""Nodes for the turn locus in a five-micro-unit longitudinal tube."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import platform

from ft_tc_crossing_roots_nodes import axes,generate,roots,BASE,N,CODE,I,scaled,demand

DLO = I(scaled(".04481420719"))
GHI = I(scaled(".4275514"))
CENTER = I(scaled(".0448192072001923"))
RAD = I(scaled(".0000050001"))
ND = 16
NAMES = (*CODE,"crossing_band_nodes")


def point(i):
    demand(0<=i<8+ND,"panel")
    if i<8:
        return i,DLO
    return 3,CENTER+RAD*roots(ND)[i-8]


def sources():
    return {"code/src/ft_tc_"+n+".py":hashlib.sha256(
            Path(__file__).with_name("ft_tc_"+n+".py").read_bytes()).hexdigest() for n in NAMES}


def run(i,out):
    axis,d = point(i)
    out.mkdir(exist_ok=False,parents=True)
    b,r=axes(axis)
    rows=[]
    for j,y in enumerate(roots(N)):
        rows.append(generate(b+r*y,d))
        (out/"status.txt").write_text(f"{j+1}/{N}",encoding="ascii")
    obj=dict(base=BASE,seed=None,J="-0.2",omega="1",delta=d.pair(),index=i,
             centre=b.pair(),half=r.pair(),nodes=N,degree=40,python=platform.python_version(),
             hashes=sources(),values=rows)
    raw = json.dumps(obj,separators=(",",":")).encode("ascii")
    (out/"values.json.gz").write_bytes(gzip.compress(raw,mtime=0))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel",type=int,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    demand(0<=args.panel<8,'worker')
    for i in range(args.panel,8+ND,8):
        run(i,args.output/str(i))
