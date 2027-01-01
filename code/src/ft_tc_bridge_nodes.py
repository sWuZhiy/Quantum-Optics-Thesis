"""Store interval short-chain traces on the bridge. No solver or git required on worker."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import platform
import time

from ft_tc_global import I, S, demand, ingredients, scaled, schur
from ft_tc_rectangle_nodes import roots

BOUNDS = (".137", ".19", ".39", ".40026")
NB, ND, DEGREE = 64, 32, 40
Q, C = "2", "1"
MODULES = ("bridge_nodes", "rectangle_nodes", "global", "open_trace", "sextic_box", "enclosure")


def sources():
    paths = [Path(__file__).with_name("ft_tc_" + k + ".py") for k in MODULES]
    return {p.name: sha256(p.read_bytes()).hexdigest() for p in paths}


def model():
    return dict(bounds=list(BOUNDS), grid=[NB, ND], degree=DEGREE, q=Q, c=C,
                J="-0.2", omega="1", scale=S, seed=None)


def axes():
    t0, t1, d0, d1 = [I(scaled(v)) for v in BOUNDS]
    return t1.inv(), t0.inv(), d0, d1


@lru_cache(None)
def grid():
    b0, b1, d0, d1 = axes()
    ts = [2 / (b0 + b1 + (b1 - b0)*s) for s in roots(NB)]
    ds = [(d0 + d1 + (d1 - d0)*t)/2 for t in roots(ND)]
    return ts, ds


def coordinates(idx):
    demand(0 <= idx < NB*ND, "invalid index")
    i, j = divmod(idx, ND)
    ts, ds = grid()
    return ts[i], ds[j]


def compute(idx):
    t, d = coordinates(idx)
    z = ingredients(t, d, DEGREE)
    p = schur(z, I(scaled(Q)), I(scaled(C)), "outside")
    # Remove the actual a4 term even at negative a4. H is analytic over both signs.
    polys = {k: v.t[3:] if k == "det" else v.t for k, v in p.items()}
    polys.update(ring=z["ring"].t, a=[z["a"]], a4=[z["local"]["a4"]])
    return dict(index=idx, T=t.pair(), delta=d.pair(),
                values={k: [[v.lo, v.hi] for v in vec] for k, vec in polys.items()})


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--base", required=True)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    src = sources()
    raw = args.output / "nodes.jsonl.gz"
    start = time.monotonic()
    with gzip.open(raw, "xt", encoding="ascii", newline="\n") as f:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for n, row in enumerate(pool.map(compute, range(NB*ND)), 1):
                demand(row["index"] == n-1, "node order")
                f.write(json.dumps(row, separators=(",", ":"))+"\n")
                if n % 64 == 0:
                    print(f"{n}/{NB*ND} elapsed={time.monotonic()-start:.1f}s", flush=True)
    demand(src == sources(), "source changed")
    record = dict(**model(), base=args.base, source=src, workers=args.workers,
                  python=platform.python_version(), seconds=time.monotonic()-start,
                  sha256=sha256(raw.read_bytes()).hexdigest())
    with (args.output / "nodes.json").open("x", encoding="utf8", newline="\n") as f:
        json.dump(record, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
