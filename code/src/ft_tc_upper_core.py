"""Zero-field quartic nodes for the lower-left part of the upper-branch window."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import platform
import subprocess
from ft_tc_enclosure import I, S, scaled, quartic_box
from ft_tc_rectangle_nodes import roots
from ft_tc_global_report import sha, ROOT, write

N = 64
BOUNDS = (".185", ".247", ".12", ".30")


def compute(index):
    i,j = divmod(index,N)
    low,high = (I(scaled(v)).inv() for v in (BOUNDS[1],BOUNDS[0]))
    beta = (low+high+(high-low)*roots(N)[i])/2
    d = I(scaled(".21"))+I(scaled(".09"))*roots(N)[j]
    f = quartic_box(beta.inv(),d).v
    return [index,f.lo,f.hi]


def sources():
    paths = [Path(__file__).with_name("ft_tc_"+s+".py") for s in
             ("upper_core","enclosure","rectangle_nodes","global_report")]
    return {p.relative_to(ROOT).as_posix():sha(p) for p in paths}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    ap.add_argument("--workers",type=int,default=2)
    args = ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    hashes = sources()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        nodes = list(pool.map(compute,range(N*N),chunksize=16))
    if hashes!=sources():
        raise RuntimeError("source changed")
    doc = dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
               seed=None,workers=args.workers,python=platform.python_version(),hashes=hashes,
               J="-0.2",omega="1",N=N,bounds=list(BOUNDS),scale=S,nodes=nodes)
    write(args.output,doc)
    print(len(nodes),"quartic nodes")
