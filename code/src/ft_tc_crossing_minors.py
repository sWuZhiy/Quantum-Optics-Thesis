"""Exact positive transfer minors at all fields, for the thermal turn locus."""
import argparse
import hashlib
import json
from math import comb, factorial
from pathlib import Path
import platform
import zlib

from ft_tc_crossing_moments import coefficients, sha, stamp, BASE
from ft_tc_deep_trace import check

A = 48
K = 13
COUNT = 5
FILES = ("ft_tc_crossing_minors.py","ft_tc_crossing_moments.py","ft_tc_deep_trace.py")


def build(cap=A, kmax=K, nodes=COUNT):
    """Table indexed by (a,k,j) with total degree p=a+2k.

    Entry = n!*p! [s^a z^j y^(2k)] E_n,
    s=beta/5, z=Delta/.8, y=beta*h/2.
    """
    rows = [{(0,0,0):1}]
    rings = []
    weights = [[comb(p+q,p) for q in range(cap+2*kmax+1)]
               for p in range(cap+2*kmax+1)]
    for n in range(1,nodes+1):
        depth = cap+2*kmax
        data = coefficients(n,(0,depth,cap,kmax))
        blocks = {}
        for p,order in enumerate(data):
            for k,terms in enumerate(order):
                a = p-2*k
                if a<=cap:
                    blocks[a,k] = [(j,b<<j) for j,b in enumerate(terms) if b]
        rings.append(blocks)
        dest = {}
        for i in range(1,n+1):
            sign = (-1)**(i-1)*factorial(n-1)//factorial(n-i)
            prev = {}
            for (a,k,j),b in rows[n-i].items():
                prev.setdefault((a,k),[]).append((j,sign*b))
            for (a,k),terms in rings[i-1].items():
                if not terms: continue
                for (r,l),v in prev.items():
                    if r+a>cap or l+k>kmax: continue
                    coef = weights[a+2*k][r+2*l]
                    w = dest.setdefault((a+r,k+l),[0]*(a+r+1))
                    for j,b in terms:
                        u = b*coef
                        for h,y in v:
                            w[j+h] += u*y
        co = {(p,k,j):q for (p,k),v in dest.items() for j,q in enumerate(v) if q}
        check(all(q>0 and k>=n-2 and j%2==0 and j<=p for (p,k,j),q in co.items()),
              "minor sign or degree")
        rows.append(co)
        print(stamp(),n,len(co),flush=True)
    return rows


def run(folder):
    folder.mkdir(parents=True,exist_ok=False)
    start = stamp()
    data = [[(*key,v) for key,v in sorted(co.items())] for co in build()]
    raw = json.dumps(data,separators=(",",":")).encode("ascii")
    payload = folder/"minors.z"
    payload.write_bytes(zlib.compress(raw,6))
    meta = dict(base=BASE,seed=None,passed=True,start=start,end=stamp(),
                J="-0.2",omega="1",python=platform.python_version(),
                A=A,K=K,nodes=COUNT,raw=hashlib.sha256(raw).hexdigest(),
                compressed=sha(payload),
                hashes={"code/src/"+f:sha(Path(__file__).with_name(f)) for f in FILES})
    with (folder/"record.json").open("x",encoding="ascii",newline="\n") as f:
        json.dump(meta,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    run(p.parse_args().output)
