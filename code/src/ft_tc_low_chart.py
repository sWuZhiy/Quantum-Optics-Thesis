"""Two fixed longitudinal fields; exact ring moments on the cold interval."""
import argparse
from math import factorial
from pathlib import Path

from ft_tc_enclosure import I, S, ONE, fmt
from ft_tc_global_report import write
from ft_tc_independent_rings import orbits
from ft_tc_open_trace import demand
from ft_tc_peak_chart import coefficients, DEGREE, ORDER
from ft_tc_scale_field import dot, point, provenance, roots, weights

N = 128
CENTER = 60*ONE/7
WIDTH = 10*ONE/7
FIELDS = (".4001",".4002")
CODE = ("low_chart","peak_chart","independent_rings","scale_coeff","scale_field",
        "enclosure","rectangle_nodes","global_report","open_trace")


def powers(label, n):
    """Polynomial matrix powers on equivalence classes, with exact integer entries."""
    demand(label in FIELDS and n in (7,8), "node")
    field = point(label)
    den = 20000
    z = field.lo*10000//S
    demand(z*S==field.lo*10000,"representable field")
    rows,diag,bonds = orbits(n,ORDER)
    a = [(4000*bonds[s]-z*(2*s.bit_count()-n), *links) for s,links in rows]
    # Bound each h^k coefficient by taking absolute values at |h|=1/2.
    demand(max(abs(row[0]) for row in a)+n*5000 <= 53*den//10,"norm")
    v = [0]*(len(rows)+1)
    for i,count in diag:
        v[i] = 1
    table = []
    denom = 1
    for p in range(DEGREE+1):
        if p:
            v = [u*v[i]+10000*(v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[h]+v[k])
                 for i,(u,b,c,d,e,f,g,h,k) in enumerate(a)]
            v.append(0)
            denom *= den
        row = []
        for r in range(ORDER+1):
            num = S*sum(v[i+r]*count for i,count in diag)
            row.append(I(num//denom,-(-num//denom)))
        table.append(row)
    return table


def run():
    demand(DEGREE==300 and ORDER==6 and
           2**12*2*256*53**301*S < factorial(301),"trace tail")
    nodes = roots(N)
    basis = list(zip(*(weights(z) for z in nodes)))
    result = []
    for label in FIELDS:
        tables = {n:powers(label,n) for n in (7,8)}
        d = point(label)
        samples = []
        for z in nodes:
            beta = CENTER+WIDTH*z
            demand(7*S<beta.lo<=beta.hi<10*S,"node range")
            samples.append(coefficients(beta,d,tables))
        polys = [[(dot(row,col)*(1 if i==0 else 2)/N).pair()
                  for i,row in enumerate(basis)] for col in zip(*samples)]
        result.append(dict(delta=fmt(d.lo),curves=polys))
        print("completed",fmt(d.lo),flush=True)
    return dict(**provenance(CODE),N=N,order=ORDER,degree=DEGREE,rows=result)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    path = cli.parse_args().output
    if path.exists():
        raise FileExistsError(path)
    write(path,run())
