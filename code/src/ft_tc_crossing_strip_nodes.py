"""Five extra longitudinal interpolation nodes for the first five powers of x."""
import argparse
from math import factorial
from pathlib import Path

from ft_tc_deep_trace import graph
from ft_tc_enclosure import I, S
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, dot, weights, roots, provenance
from ft_tc_strong_moments import CENTER, WIDTH, N, CODE, DEPTH, spectrum
from ft_tc_strong_trace import advance

LABELS = ("0.3975","0.398","0.399","0.4","0.4005")
K = 5
DEN = 4000
MODULES = (*CODE,"crossing_strip_nodes")


def table(n,label):
    """Closed-path powers for n=6,7. Keep the old h=1/32 tail budget."""
    z, rem = divmod(point(label).lo*DEN,2*S)
    demand(not rem and 6<=n<=7 and label in LABELS and DEN==4000, "node")
    links,diagonal = graph(n,K,10*z)
    demand(all(row[0]%10==0 for row in links),"integer graph")
    rows = [(row[0]//10,*row[1:]) for row in links]
    demand(20*(2*max(abs(row[0]) for row in rows)+125*n)<=2*DEN*100,"row norm")
    v = [0]*(len(rows)+1)
    for i,_ in diagonal:
        v[i] = 1
    scale, result = 1,[]
    for j in range(DEPTH+1):
        if j:
            v = advance(v,rows)
            scale *= DEN
        row = []
        for i in range(K+1):
            u = S*sum(v[a+i]*w for a,w in diagonal)
            row.append(I(u//scale,-(-u//scale)))
        result.append(row)
    demand(result[0][0].lo==S*2**n and result[2][1].lo==S*n*2**(n-2),"power sum")
    return result


def run():
    data = provenance(MODULES)
    demand(K==5 and DEPTH==450 and N==128 and 2**113*100**451*S<factorial(451),"tail")
    z = roots(N)
    basis = list(zip(*(weights(v) for v in z)))
    rows = []
    for label in LABELS:
        tables = {n:table(n,label) for n in (K+1,K+2)}
        samples = [spectrum(CENTER+WIDTH*t,point(label),tables,K) for t in z]
        curves = [[(dot(a,b)*(1 if i==0 else 2)/N).pair()
                   for i,a in enumerate(basis)] for b in zip(*samples)]
        rows.append(dict(delta=label,curves=curves))
        print(label,flush=True)
    demand(provenance(MODULES)["hashes"]==data["hashes"],"source drift")
    return dict(**data,N=N,order=K,degree=DEPTH,center=CENTER.pair(),width=WIDTH.pair(),
                passed=True,rows=rows)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    args.output.parent.mkdir(exist_ok=True,parents=True)
    write(args.output,run())
