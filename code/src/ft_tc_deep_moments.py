"""Infinite-chain field expansion at Delta=.40005 via ring lengths 8 and 9."""
import argparse
from math import factorial
from pathlib import Path

from ft_tc_enclosure import I, S, ONE, fmt
from ft_tc_global_report import write
from ft_tc_low_moments import CODE, ORDER, DEPTH, N, graph, moments
from ft_tc_open_trace import demand
from ft_tc_scale_field import dot, point, provenance, roots, weights

CENTER = 575*ONE/63
WIDTH = 125*ONE/63
D = point(".40005")
SOURCE = (*CODE,"low_moments","deep_moments","rectangle","bridge_thermal","upper_bounds")


def traces(n):
    """Integer orbit powers. Row sums include h with modulus 1/2."""
    rows,diag,bonds = graph(n)
    scale = 40000
    data = [(8000*bonds[i]-8001*(2*i.bit_count()-n),*adj) for i,*adj in rows]
    demand(8001*2*S==scale*D.lo==scale*D.hi and
           max(abs(u[0]) for u in data)+10000*n <= 66*scale*9//100, "norm")
    v = [0]*(len(data)+1)
    for i,_ in diag:
        v[i] = 1
    den = 1
    table = []
    for p in range(DEPTH+1):
        if p:
            v = [u*v[i]+20000*(v[a]+v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[h]+v[j])
                 for i,(u,a,b,c,d,e,f,g,h,j) in enumerate(data)]
            v.append(0)
            den *= scale
        y = []
        for k in range(ORDER+1):
            m = S*sum(v[i+k]*w for i,w in diag)
            y.append(I(m//den,-(-m//den)))
        table.append(y)
    return table


def run():
    demand(DEPTH==300 and ORDER==7 and N==128 and
           2**14*2*512*66**301*S < factorial(301),"tail")
    nodes = roots(N)
    basis = list(zip(*(weights(z) for z in nodes)))
    tables = {n:traces(n) for n in (8,9)}
    samples = []
    for z in nodes:
        beta = CENTER+WIDTH*z
        demand(7*S<beta.lo<=beta.hi and 9*beta.hi<=100*S,"beta")
        samples.append(moments(beta,D,tables))
    polys = [[(dot(a,b)*(1 if i==0 else 2)/N).pair()
              for i,a in enumerate(basis)] for b in zip(*samples)]
    return dict(**provenance(SOURCE),N=N,degree=DEPTH,order=ORDER,
                center=CENTER.pair(),half_width=WIDTH.pair(),
                rows=[dict(delta=fmt(D.lo),curves=polys)])


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    path = cli.parse_args().output
    if path.exists():
        raise FileExistsError(path)
    write(path,run())
