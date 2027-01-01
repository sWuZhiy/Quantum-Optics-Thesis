"""Temperature/longitudinal-field interpolation data for peak derivatives.

Recover through h^12 via two exact integer power traces.  The interpolation
bounds and independent checks are in ft_tc_peak_band.py.
"""
import argparse
from math import factorial
from pathlib import Path

from ft_tc_enclosure import I, S, ZERO, ONE, fmt
from ft_tc_global_report import write
from ft_tc_independent_rings import orbits
from ft_tc_open_trace import demand
from ft_tc_scale_coeff import _known, _power
from ft_tc_scale_field import B, W, dot, point, provenance, roots, weights

N = 64
ORDER = 6
DEGREE = 300
DEN = 800000
OLD = Path(__file__).resolve().parents[2]/"results/runs/2027-01-01-ft-tc-scaling"


def powers(j, n):
    # Delta=(160100+j)/400000. Each return path has at most 12 flips.
    demand(-4 <= j <= 4 and n in (7,8), "node")
    rows, diag, bonds = orbits(n, ORDER)
    a = [(160000*bonds[s]-(160100+j)*(2*s.bit_count()-n), *links)
         for s, links in rows]
    demand(max(abs(row[0]) for row in a)+n*400000 <= 62*DEN*100//837, "norm")
    v = [0]*(len(rows)+1)
    for i, count in diag:
        v[i] = 1
    table = []
    den = 1
    for p in range(DEGREE+1):
        if p:
            v = [u*v[i]+400000*(v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[h]+v[k])
                 for i, (u,b,c,d,e,f,g,h,k) in enumerate(a)]
            v.append(0)
            den *= DEN
        row = []
        for r in range(ORDER+1):
            num = S*sum(v[i+r]*count for i,count in diag)
            row.append(I(num//den, -(-num//den)))
        table.append(row)
    return table


def coefficients(beta, d, tables):
    a,b = [(beta*(point(".2")+q*d/2)).exp() for q in (1,-1)]
    gap = ((a-b)*(a-b)+4*(-2*beta/5).exp()).sqrt()
    lam = (a+b+gap)/2
    rho = (a+b-gap)/(2*lam)
    demand(0 < rho.lo < S and rho.hi < S, "spectrum")
    traces = {}
    for n, rows in tables.items():
        y = rows[-1]
        for k in range(DEGREE,0,-1):
            y = [v+beta*w/k for v,w in zip(rows[k-1],y,strict=True)]
        norm = _power(lam,n)
        traces[n] = [(v+I(-1,1))/norm for v in y]
        demand(not (traces[n][0]-1-_power(rho,n)).sign(), "zero trace")
    p, q, log = [ONE], [rho], [ZERO]
    for k in range(1,ORDER+1):
        l,u = [(traces[n][k]-_known(p,n)-_known(q,n))/n for n in (7,8)]
        p.append((u-rho*l)/(1-rho))
        q.append((l-u)/(_power(rho,6)*(1-rho)))
        log.append(p[k]-sum((i*log[i]*p[k-i] for i in range(1,k)),ZERO)/k)
    return [-v/beta for v in log[1:]]


def run():
    demand(2*256*62**(DEGREE+1)*S < factorial(DEGREE+1) and DEGREE+2 > 124,
           "exponential tail")
    nodes = roots(N)
    basis = list(zip(*(weights(z)[:N] for z in nodes)))
    result = []
    for j in range(-4,5):
        d = I((160100+j)*S//400000)
        tables = {n:powers(j,n) for n in (7,8)}
        samples = [coefficients(B+W*z,d,tables) for z in nodes]
        polys = [[(dot(row,col)*(1 if i==0 else 2)/N).pair()
                  for i,row in enumerate(basis)] for col in zip(*samples)]
        result.append(dict(delta=fmt(d.lo),curves=polys))
        print("completed",fmt(d.lo),flush=True)
    return dict(**provenance(("peak_chart","independent_rings","scale_coeff",
             "scale_field","enclosure","rectangle_nodes","global_report","open_trace")),
             N=N,order=ORDER,degree=DEGREE,rows=result)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    path = cli.parse_args().output
    if path.exists():
        raise FileExistsError(path)
    write(path,run())
