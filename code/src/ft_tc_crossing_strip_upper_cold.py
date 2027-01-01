"""Cold exclusion without assuming the sign of latent heat or even coexistence."""
import argparse
from fractions import Fraction as F
from pathlib import Path

from ft_tc_crossing_strip_upper_local import UpperStrip, UPPER
from ft_tc_crossing_strip_edge_cold import (CODE, Family, START, ONE, I, point, demand, fmt,
                                            write, contiguous, provenance, BETA, exponential,
                                            interval, STOP, COLD, PROBE, PROBE_PRICE, SECTIONS,
                                            ground_above, tangent, global_bands, LEFT)
from ft_tc_scale_field import power

SOURCES = (*CODE,"crossing_strip_upper_local","crossing_strip_upper_cold")
COUNT = 10


def alpha(d):
    """Lower bound on (alpha-alpha0)/exp(-beta*(.8+d)), including the T=0 limit."""
    def weight(e):
        return I(0,(-e/START).exp().hi)
    A,C = point(".8")+d,point(".8")-d
    z,q = weight(A),weight(d)
    k = 2/(1-q+((1-q)*(1-q)+4*z).sqrt())
    l = 1+z*k
    loss = 2*k+k*k+z*(k*k+2*k*k*k)+z*z*power(k,4)
    s = (-1/A+2*k*(1-q)/d+k*k*q*q*(1-weight(C))/C-loss/A)/(4*l*l*(1+z*k*k))
    demand(s.lo>0,"lower response")
    return s


def cell(family,a,b):
    edge = F(".0005")-F("1.45")*(a-F(".4"))
    demand(0<edge<STOP,"cold field")
    m,anchor = tangent(a,b)
    checks = []
    for d,y in zip((a,b),m,strict=True):
        checks.append([ground_above(d,edge,STOP,F(0),COLD-4*y),
                       ground_above(d,F(0),edge,F(0),PROBE-4*(y+PROBE_PRICE)),
                       *[ground_above(d,l,r,c,-4*y) for l,r,c,_ in SECTIONS]])
    d = I(interval(a).lo,interval(b).hi)
    lower,upper = interval(min(m)),interval(max(m)+PROBE_PRICE)
    p = interval(edge)*upper
    beta = BETA*10/11
    cost = exponential(-beta*(a+F(".8")))/(interval(beta)*(1-exponential(-beta*a)))
    latent = 10*(cost+interval(edge*PROBE_PRICE))
    # Entropy is nonnegative. Bound each side separately by one forward secant.
    witness = UpperStrip(family,d).arc(point(".125"))
    margins = dict(M=witness["M"]-upper,P=witness["P"]-p,Q=witness["Q"]-latent)
    demand(min(v.lo for v in margins.values())>0,"cooler maxima")
    return dict(delta=d.pair(),trial=anchor,x_max=str(edge),checks=checks,
                M=[fmt(lower.lo),fmt(upper.hi)],
                P_max=fmt(p.hi),abs_Q_max=fmt(latent.hi),
                margins={k:fmt(v.lo) for k,v in margins.items()})



def run(folder):
    family = Family(folder)
    info = provenance(SOURCES,family.files)
    a,b = map(F,UPPER.pair())
    demand(BETA==F(50,3) and b-LEFT<=F(".002") and F(".8")-b>=LEFT,"uniform rates")
    sign = alpha(UPPER)
    bands = global_bands()
    grid = [a+(b-a)*i/COUNT for i in range(COUNT+1)]
    rows = [cell(family,l,r) for l,r in zip(grid,grid[1:])]
    contiguous(rows,"delta",UPPER.lo,UPPER.hi)
    demand(info["hashes"]==provenance(SOURCES,family.files)["hashes"],"source drift")
    return dict(**info,passed=True,delta=UPPER.pair(),T=["0",fmt(START.hi)],S=sign.pair(),
                bands=bands,cells=rows,witness="T=.125. Every possible optimizer is tested.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
