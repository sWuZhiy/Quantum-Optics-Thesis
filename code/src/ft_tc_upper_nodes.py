"""Short-segment enclosures at Chebyshev roots for the two upper-branch panels."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import platform
import time

from ft_tc_enclosure import S, I, scaled
from ft_tc_global import ingredients, schur
from ft_tc_open_trace import demand
from ft_tc_rectangle_nodes import roots

MODULES = ("upper_nodes", "rectangle_nodes", "global", "open_trace", "enclosure", "sextic_box")
Q, C = "1.35", ".65"
# Number of roots in inverse temperature and field, two coordinate pairs.
PANELS = {"cap": (32, 64, ".247", ".26", ".12", ".304"),
          "arm": (64, 32, ".185", ".26", ".30", ".39")}
DEGREE = 40


def coordinates(panel, idx):
    nb, nd, t0, t1, d0, d1 = PANELS[panel]
    demand(0 <= idx < nb*nd, "invalid node")
    i,k = divmod(idx, nd)
    bmin, bmax = I(scaled(t1)).inv(), I(scaled(t0)).inv()
    u, v = I(scaled(d0)), I(scaled(d1))
    beta = (bmin+bmax+(bmax-bmin)*roots(nb)[i])/2
    return beta.inv(), (u+v+(v-u)*roots(nd)[k])/2


def compute(job):
    panel, idx = job
    t, d = coordinates(panel,idx)
    z = ingredients(t, d, DEGREE)
    tests = schur(z, I(scaled(Q)), I(scaled(C)), "outside")
    # Interpolate H even at negative quartic. Its sign is needed only when a4>=0.
    polys = {name:v.t[3:] if name=="det" else v.t for name,v in tests.items()}
    if panel=="arm":
        polys["ring"] = z["ring"].t
    polys.update(a=[z["a"]], a4=[z["local"]["a4"]])
    return dict(index=idx,T=t.pair(),delta=d.pair(),
                values={k:[[v.lo,v.hi] for v in vs] for k,vs in polys.items()})


def sources():
    files = [Path(__file__).with_name("ft_tc_"+s+".py") for s in MODULES]
    return {f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in files}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", required=True, type=Path)
    ap.add_argument("--panel", choices=PANELS, required=True)
    ap.add_argument("--workers", default=2, type=int)
    ap.add_argument("--base", required=True)
    args = ap.parse_args()
    out = args.output
    out.mkdir(parents=True,exist_ok=False)
    src = sources()
    start = time.time()
    nb, nd, *bounds = PANELS[args.panel]
    total = nb*nd
    raw = out/"nodes.jsonl.gz"
    with gzip.open(raw,"xt",encoding="ascii",newline="\n") as f:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            jobs = ((args.panel,i) for i in range(total))
            for n,result in enumerate(pool.map(compute,jobs),1):
                demand(result["index"]==n-1,"node order drift")
                f.write(json.dumps(result,separators=(",",":"))+"\n")
                if n%64==0:
                    print(f"{n}/{total} elapsed={time.time()-start:.1f}s",flush=True)
    demand(src==sources(),"source drift")
    meta = dict(seed=None,J="-0.2",omega="1",q=Q,c=C,panel=args.panel,grid=[nb,nd],
                bounds=bounds,degree=DEGREE,workers=args.workers,base=args.base,source=src,
                python=platform.python_version(),seconds=time.time()-start,
                sha256=hashlib.sha256(raw.read_bytes()).hexdigest())
    with (out/"nodes.json").open("x",encoding="utf8",newline="\n") as f:
        json.dump(meta,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
