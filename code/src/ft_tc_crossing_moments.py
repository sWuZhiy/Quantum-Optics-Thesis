"""Exact mixed moments for a continuous-time Fredholm calculation.

Tr[(sum ZZ + (d0+v) sum Z + u sum X)^p] in powers v^j u^(2k).
The one-site ring has one self bond, the two-site ring two bonds.
High-order unused longitudinal powers are discarded arithmetically.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import zlib

from ft_tc_deep_trace import graph, check

BASE = "a45f41dfe9b1105a43522dcf8dd4f56da04bcb69"
# d0, number of powers, highest longitudinal power, highest power in x
PARAM = {"weak": (0,114,22,26), "strong": (1,168,18,22)}


def stamp():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def make(n, k, d0):
    """Reuse the exact pair graph. Magnetization is recovered before packing."""
    a, diag = graph(n,k,0)
    b, diag2 = graph(n,k,1)
    check(diag==diag2 and len(a)==len(b), "orbits")
    pairs = []
    for (v,*adj),(z,*adj2) in zip(a,b,strict=True):
        check(v%8000==0 and adj==adj2 and abs(v-z)<=n, "graph")
        spin = z-v
        check(all(t==-1 for t in adj[n:]),"padding")
        pairs.append((v//8000+d0*spin,spin,*adj[:n],*([-1]*(8-n))))
    return pairs,diag


def coefficients(n, param, verbose=False):
    d0, depth, degree, order = param
    check(1<=n<=8 and d0 in (0,1), "ring")
    # Absolute coefficient sum of an entry after p multiplications is at most
    # ((3+d0)n)^p. Encode the signed longitudinal polynomial in equal lanes.
    width = (2*(1<<n)*((3+d0)*n)**depth).bit_length()
    mask = (1 << (width*(degree+1)))-1
    digit = (1<<width)-1
    half = 1<<(width-1)
    rows,diag = make(n,order,d0)
    v = [0]*(len(rows)+1)
    for i,_ in diag:
        v[i] = 1
    out = []
    for p in range(depth+1):
        if p:
            v = [((a*v[i]+((s*v[i])<<width)+v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[h]+v[j])&mask)
                 for i,(a,s,b,c,d,e,f,g,h,j) in enumerate(rows)]
            v.append(0)
        vals = []
        for k in range(min(order,p//2)+1):
            raw = sum(v[i+k]*m for i,m in diag)
            z = []
            for l in range(min(degree,p-2*k)+1):
                a = ((raw+half)&digit)-half
                raw = (raw-a)>>width
                check(abs(a)<half and (d0 or l%2==0 or a==0), "packing")
                z.append(a)
            vals.append(z)
        out.append(vals)
        if verbose and p%10==0:
            print(stamp(),n,p,depth,len(rows),flush=True)
    return out


def calculate(n, label, path):
    start = stamp()
    param = PARAM[label]
    data = coefficients(n,param,True)
    packet = json.dumps(data,separators=(",",":")).encode("ascii")
    path.mkdir(exist_ok=False,parents=True)
    target = path/"powers.z"
    target.write_bytes(zlib.compress(packet,6))
    keys = [Path(__file__),Path(__file__).with_name("ft_tc_deep_trace.py")]
    meta = dict(base=BASE, J="-0.2", omega="1", seed=None, python=platform.python_version(),
                start=start, end=stamp(), passed=True, n=n, label=label, param=param,
                hashes={"code/src/"+p.name:sha(p) for p in keys},
                packed=sha(target), raw=hashlib.sha256(packet).hexdigest())
    with (path/"record.json").open("x",encoding="ascii",newline="\n") as f:
        json.dump(meta,f,indent=2)
        f.write("\n")
    print("done",label,n,meta["packed"],flush=True)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--label",choices=PARAM,required=True)
    cli.add_argument("--n",nargs="+",type=int,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    for n in args.n:
        calculate(n,args.label,args.output/f"{args.label}-{n}")
