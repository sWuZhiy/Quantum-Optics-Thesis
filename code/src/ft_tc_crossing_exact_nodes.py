"""One-sided longitudinal anchor for all T outside the scaling rectangle."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import platform

from ft_tc_crossing_roots_nodes import axes,generate,roots,BASE,N,CODE,I,scaled,demand

DLO = I(scaled(".044819207198"))
GHI = I(scaled(".427548857858"))
NAMES = (*CODE,"crossing_exact_nodes")


def sources():
    return {"code/src/ft_tc_"+n+".py":hashlib.sha256(
            Path(__file__).with_name("ft_tc_"+n+".py").read_bytes()).hexdigest() for n in NAMES}


def run(i,out):
    demand(0<=i<8,"panel")
    out.mkdir(exist_ok=False,parents=True)
    b,r=axes(i)
    rows=[]
    for j,y in enumerate(roots(N)):
        rows.append(generate(b+r*y,DLO))
        (out/"status.txt").write_text(f"{j+1}/{N}",encoding="ascii")
    obj=dict(base=BASE,seed=None,J="-0.2",omega="1",delta=DLO.pair(),index=i,
             centre=b.pair(),half=r.pair(),nodes=N,degree=40,python=platform.python_version(),
             hashes=sources(),values=rows)
    raw = json.dumps(obj,separators=(",",":")).encode("ascii")
    (out/"values.json.gz").write_bytes(gzip.compress(raw,mtime=0))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel",type=int,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    run(args.panel,args.output)
