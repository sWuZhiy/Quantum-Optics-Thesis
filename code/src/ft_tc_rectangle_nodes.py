"""Interval Taylor coefficients at the 64 x 8 Chebyshev nodes.

At any parameter (including negative quartic) store det G after removing
its exact terms through x^2. Its positivity will only be used when a4>=0.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import platform
import time

from ft_tc_global import ingredients, schur, S, I, ONE, ZERO, demand, scaled

NB,ND,DEGREE=64,8,40
MODULES=("rectangle_nodes","global","open_trace","enclosure","sextic_box")


def roots(n):
    """Cosine nodes in descending order by the half-angle formula."""
    if n==1:
        return [ZERO]
    demand(n>1 and n%2==0,"need a power of two")
    left=[((1+c)/2).sqrt() for c in roots(n//2)]
    return left+[-v for v in left[::-1]]


def coordinates(i,k):
    return 7/(60+10*roots(NB)[i]), I(scaled(".40018"))+I(scaled(".00008"))*roots(ND)[k]


def compute(index):
    i,k=divmod(index,ND)
    t,d=coordinates(i,k)
    z=ingredients(t,d,DEGREE)
    tests=schur(z,I(2*S),ONE,"outside")
    polynomials={name:v.t[3:] if name=="det" else v.t for name,v in tests.items()}
    polynomials.update(ring=z["ring"].t,a=[z["a"]],a4=[z["local"]["a4"]])
    return dict(index=index,T=t.pair(),delta=d.pair(),
                values={k:[[v.lo,v.hi] for v in vec] for k,vec in polynomials.items()})


def sources():
    files=[Path(__file__).with_name("ft_tc_"+s+".py") for s in MODULES]
    return {f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in files}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",required=True,type=Path)
    ap.add_argument("--workers",default=2,type=int)
    ap.add_argument("--base",required=True)
    args=ap.parse_args()
    out=args.output
    out.mkdir(parents=True,exist_ok=False)
    src=sources()
    start=time.time()
    total=NB*ND
    with gzip.open(out/"nodes.jsonl.gz","xt",encoding="ascii",newline="\n") as f:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for n,result in enumerate(pool.map(compute,range(total)),1):
                demand(result["index"]==n-1,"node order drift")
                f.write(json.dumps(result,separators=(",",":"))+"\n")
                if n%16==0:
                    print(f"{n}/{total} elapsed={time.time()-start:.1f}s",flush=True)
    demand(src==sources(),"source drift")
    meta=dict(seed=None,J="-0.2",omega="1",NB=NB,ND=ND,degree=DEGREE,
              workers=args.workers,base=args.base,source=src,python=platform.python_version(),
              seconds=time.time()-start,sha256=hashlib.sha256((out/"nodes.jsonl.gz").read_bytes()).hexdigest())
    with (out/"nodes.json").open("x",encoding="utf8",newline="\n") as f:
        json.dump(meta,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
