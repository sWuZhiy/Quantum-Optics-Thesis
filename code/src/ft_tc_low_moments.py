"""Refine h^12 using h^14 and a different pair (8,9) of spatial moments."""
import argparse
from functools import lru_cache
from math import factorial
from pathlib import Path

from ft_tc_enclosure import I, S, ZERO, ONE, fmt
from ft_tc_global_report import write
from ft_tc_low_chart import N, CENTER, WIDTH, FIELDS, CODE
from ft_tc_open_trace import demand
from ft_tc_scale_coeff import _known
from ft_tc_scale_field import point, power, provenance, dot, roots, weights

ORDER = 7
DEPTH = 300


@lru_cache(maxsize=2)
def graph(n):
    """Project pairs to their dihedral and transposition orbits, padding to nine."""
    demand(n in (8,9), "moment")
    d = 1 << n
    def rot(i):
        return ((i << 1) & (d-1)) | (i >> (n-1))

    def images(i):
        j = int(format(i, "0%db" % n)[::-1], 2)
        for _ in range(n):
            yield i
            yield j
            i,j = rot(i),rot(j)
    perm = [list(images(i)) for i in range(d)]
    index = {}
    pairs = []
    diag = []
    count = 0
    for a in range(d):
        for b in range(a,d):
            dist = (a^b).bit_count()
            if dist>ORDER or (a,b) in index:
                continue
            orbit = set(zip(perm[a],perm[b]))
            for i,j in orbit:
                index[i,j] = index[j,i] = count
            if a==b:
                diag.append((count,len(orbit)))
            pairs.append((a,b,dist))
            count += ORDER+1-dist
    demand(sum(m for _,m in diag)==d, "lost a diagonal orbit")
    rows = []
    for a,b,dist in pairs:
        for r in range(ORDER+1-dist):
            adj = []
            for j in range(n):
                w = a^(1<<j)
                e = (w^b).bit_count()
                k = (dist+2*r-1-e)//2
                if 0<=k<=ORDER-e:
                    adj.append(index[w,b]+k)
            rows.append((a,*(adj+[-1]*(9-len(adj)))))
    return rows,diag,[n-2*(a^rot(a)).bit_count() for a in range(d)]


def traces(label,n):
    demand(label in FIELDS, "label")
    rows,diag,bonds = graph(n)
    scale = 20000
    z = int(label[1:])
    data = [(4000*bonds[i]-z*(2*i.bit_count()-n),*adj) for i,*adj in rows]
    demand(max(abs(u[0]) for u in data)+5000*n <= 59*scale//10, "norm")
    v = [0]*(len(data)+1)
    for i,_ in diag:
        v[i] = 1
    den = 1
    table = []
    for p in range(DEPTH+1):
        if p:
            v = [u*v[i]+10000*(v[a]+v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[h]+v[j])
                 for i,(u,a,b,c,d,e,f,g,h,j) in enumerate(data)]
            v.append(0)
            den *= scale
        y = []
        for k in range(ORDER+1):
            m = S*sum(v[i+k]*w for i,w in diag)
            y.append(I(m//den,-(-m//den)))
        table.append(y)
    return table


def moments(beta,delta,tables):
    a,b = [(beta*(point(".2")+q*delta/2)).exp() for q in (1,-1)]
    gap = ((a-b)*(a-b)+4*(-2*beta/5).exp()).sqrt()
    lam = (a+b+gap)/2
    rho = (a+b-gap)/(2*lam)
    demand(0<rho.lo<=rho.hi<S,"eigenvalues")
    y = {}
    for n,table in tables.items():
        line = table[-1]
        for k in range(DEPTH,0,-1):
            line = [v+beta*w/k for v,w in zip(table[k-1],line,strict=True)]
        norm = power(lam,n)
        y[n] = [(u+I(-1,1))/norm for u in line]
        demand(not (y[n][0]-1-power(rho,n)).sign(), "trace at zero field")
    p,q,log = [ONE],[rho],[ZERO]
    for k in range(1,ORDER+1):
        l,u = [(y[n][k]-_known(p,n)-_known(q,n))/n for n in (8,9)]
        q.append((l-u)/(power(rho,7)*(1-rho)))
        p.append((u-rho*l)/(1-rho))
        log.append(p[k]-sum((i*log[i]*p[k-i] for i in range(1,k)),ZERO)/k)
    return [-v/beta for v in log[1:]]


def run():
    demand(DEPTH==300 and 2**14*2*512*59**301*S < factorial(301),"tail")
    nodes = roots(N)
    basis = list(zip(*(weights(z) for z in nodes)))
    result = []
    for label in FIELDS:
        tables = {n:traces(label,n) for n in (8,9)}
        d = point(label)
        samples = [moments(CENTER+WIDTH*z,d,tables) for z in nodes]
        polys = [[(dot(a,b)*(1 if i==0 else 2)/N).pair()
                  for i,a in enumerate(basis)] for b in zip(*samples)]
        result.append(dict(delta=fmt(d.lo),curves=polys))
        print("completed",fmt(d.lo),flush=True)
    return dict(**provenance((*CODE,"low_moments","rectangle","bridge_thermal","upper_bounds")),
                N=N,order=ORDER,degree=DEPTH,rows=result)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    path = parser.parse_args().output
    if path.exists():
        raise FileExistsError(path)
    write(path,run())
