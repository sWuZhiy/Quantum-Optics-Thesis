"""Independent adjacent pair for the strongest single-temperature slice."""
import argparse
from math import factorial
from pathlib import Path

from ft_tc_deep_series import spectrum, DEPTH
from ft_tc_deep_slice_nodes import BETA, STEP, RADIUS, T, HC, LOG, MODULES, contour
from ft_tc_deep_trace import graph, advance, DEN
from ft_tc_enclosure import I, S, ZERO, fmt
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, power, pm, provenance

LABEL = "0.3985"
D = point(LABEL)
ORDER = 8
DEG = 264
SOURCES = (*MODULES,"deep_trace","deep_series","deep_slice_more")


def table(n):
    z = 7970
    demand(n in (9,10) and z*2*S==DEN*D.lo and
           n*(point(".45")+D/2).hi*(BETA+STEP).hi<53*S*S,"field norm")
    demand(2**16*2*1024*53**(DEG+1)*S<factorial(DEG+1) and 2*53<=DEG<DEPTH,
           "ring tail")
    rows,diag = graph(n,ORDER,z)
    v = [0]*(len(rows)+1)
    for j,_ in diag:
        v[j] = 1
    factors = []
    den = 1
    for p in range(DEG+1):
        if p:
            v = advance(v,rows)
            den *= DEN
        line = []
        for k in range(ORDER+1):
            u = S*sum(v[i+k]*count for i,count in diag)
            line.append(I(u//den,-(-u//den)))
        factors.append(line)
    demand(factors[2][1].lo==factors[2][1].hi==n*2**(n-2)*S,"matrix powers")
    # spectrum expects the 330-degree layout. Missing higher powers are
    # covered by its final +/-1 ulp interval, checked here for degree 264.
    return factors+[[ZERO]*(ORDER+1)]*(DEPTH-DEG)


def run():
    src = provenance(SOURCES)
    proof = contour(D)
    tables = {}
    for n in (9,10):
        tables[n] = table(n)
        print("ring",n,flush=True)
    vals = spectrum(BETA,D,tables,ORDER)
    def slope(step):
        v,u = [spectrum(b,D,tables,ORDER) for b in (BETA+step,BETA-step)]
        q = step/RADIUS
        out = []
        for k,(a,b) in enumerate(zip(v,u,strict=True),1):
            radius = LOG/((BETA-RADIUS)*power(HC,2*k))
            err = radius*q*q/(RADIUS*(1-q*q))
            out.append(-BETA*BETA*((a-b)/(2*step)+pm(err)))
        return out
    at = slope(STEP)
    demand(all(not (a-b).sign() for a,b in zip(at,slope(point("1e-8")),strict=True)),
           "temperature derivative")
    demand(src["hashes"]==provenance(SOURCES)["hashes"],"source drift")
    return dict(**src,delta=LABEL,order=ORDER,degree=DEG,T=fmt(T.lo),contour=proof,
                a=[v.pair() for v in vals],a_T=[v.pair() for v in at],
                beta_step=fmt(STEP.lo),check_step="1e-8")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    opt = cli.parse_args()
    if opt.output.exists():
        raise FileExistsError(opt.output)
    write(opt.output,run())
