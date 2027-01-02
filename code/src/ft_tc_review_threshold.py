"""Numerical longitudinal bracket for loss of the T=0 excess at A=B."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import ft_tc_review_peaks as op
from ft_tc_review_minors import provenance, save, require

SAMPLES = (".397990", ".397992", ".397993", ".397994", ".397996", ".398000")
LENGTHS = (8, 9, 10, 11)


def run():
    grid = op.field_nodes(.046)
    results = []
    for d in SAMPLES:
        prev = op.spectrum(7,float(d),grid)
        levels = []
        for n in LENGTHS:
            cur = op.spectrum(n,float(d),grid)
            for stride in (2,1):
                def at(t):
                    return op.station(grid,cur,prev,t,stride)
                # The T grid locates the two candidate maxima. Solves use continuous T.
                a = op.split_peaks(at, [0.]+[i/400 for i in range(46,64)])
                j = a["joint"]
                levels.append(dict(n=n,nodes=op.DEG//stride,P0=a["P0"],peak=a["peak_P"],
                                   T=j["T"], g=j["g"], fraction=j["fraction"],
                                   P=j["P"],excess=j["excess"]))
            prev = cur
        results.append(dict(delta=d,levels=levels))
        print(d,*[f"{s['excess']:.5g}" for s in levels[-4:]],flush=True)
    changes = []
    for i in range(len(results[0]["levels"])):
        seq = [(float(r["delta"]),r["levels"][i]["excess"]) for r in results]
        row = results[0]["levels"][i]
        for (x,a),(y,b) in zip(seq,seq[1:]):
            if a < 0 < b:
                changes.append(dict(n=row["n"],nodes=row["nodes"],low=x,high=y,
                                    secant=x-a*(y-x)/(b-a)))
    require(all(any(v["n"]==n and v["nodes"]==k for v in changes)
                for n in (10,11) for k in (8,16)), "missed sign change")
    return dict(**provenance(Path(__file__).resolve(),Path(op.__file__).resolve()),
                numpy=op.np.__version__,scipy=op.scipy.__version__,threads=1,passed=True,
                results=results,changes=changes,grid=grid.tolist(),
                scope="Finite open differences. Secants are diagnostic only.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    args = p.parse_args()
    require(not args.output.exists(),"output exists")
    save(args.output,run())
