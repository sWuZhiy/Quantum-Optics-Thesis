"""A sixth coefficient at the center, using the unscaled orbit tables."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_nodes import (MODULES, S, I, CENTER, WIDTH, N, DEPTH, roots, weights,
                                        graph, point, provenance, spectrum, dot, demand, write)
from ft_tc_deep_trace import advance


def powers(n):
    # Same Taylor budget as in the neighboring nodes; here the integer scale is 40000.
    links,diag = graph(n,6,7980)
    demand(n in (7,8) and 20*(2*max(abs(row[0]) for row in links)+1250*n)<=8000000,
           "center graph norm")
    a = [0]*(len(links)+1)
    for i,_ in diag:
        a[i] = 1
    rows = []
    for j in range(DEPTH+1):
        if j:
            a = advance(a,links)
        nums = [S*sum(a[i+k]*w for i,w in diag) for k in range(7)]
        den = 40000**j
        rows.append([I(v//den,-(-v//den)) for v in nums])
    return rows


def run():
    meta = provenance((*MODULES,"crossing_strip_center"))
    tables = {n:powers(n) for n in (7,8)}
    z = roots(N)
    samples = [spectrum(CENTER+WIDTH*t,point(".399"),tables,6) for t in z]
    basis = list(zip(*(weights(v) for v in z)))
    curves = [[(dot(a,b)*(1 if i==0 else 2)/N).pair()
               for i,a in enumerate(basis)] for b in zip(*samples)]
    demand(meta["hashes"]==provenance((*MODULES,"crossing_strip_center"))["hashes"],
           "source drift")
    return dict(**meta,delta="0.399",N=N,order=6,degree=DEPTH,passed=True,curves=curves)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run())
