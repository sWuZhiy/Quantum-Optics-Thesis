"""Cold witnesses below d=.3985, including a separate excitation-floor audit."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_cold import (F, BETA, FLOOR, CEILING, TINY, PROBE,
    PROBE_PRICE, trial, ground_above, interval, point, I, fmt, demand,
    exponential, certify, provenance, write, contiguous, SOURCES as MODULES)
from ft_tc_crossing_strip_low_local import Family, LowStrip, LOW, START, SOURCES

CODE = tuple(dict.fromkeys((*MODULES,*SOURCES,"crossing_strip_low_cold")))
LEFT,RIGHT = map(F,LOW.pair())
COUNT = 20
STOP,COLD = F(".009"),F("7.34e-9")
SECTIONS = [(STOP,F(".02"),F("4e-9"),F("1.16")),
            (F(".02"),F(".06"),F("1.5e-7"),F("1.09")),
            (F(".06"),F("1.5"),F("1e-6"),F(".92"))]


def global_bands():
    gap = LEFT+F(".8")
    price = F(".002")
    demand(price>=RIGHT-LEFT and 4/LEFT<11 and RIGHT<=F(".4"),"uniform shifts")
    rates = [(1,1,F("1.3")),(2,2,F(".45")),(4,1,F(0))]
    checks = []
    for i,n,r in rates:
        demand(gap-(r+price+4*CEILING)*STOP>1,"positive excitation floor")
        checks.append(certify(4,0,STOP,gap,-r-4*FLOOR,i,delta=LEFT))
    loss = [(n,gap,r+price) for _,n,r in rates]+[(11,4*LEFT,F(11))]
    costs = []
    for c,beta in ((COLD,BETA),(PROBE,BETA*10/11)):
        demand(all(v-(r+c)*STOP>0 for _,v,r in loss),"thermal rate")
        cost = sum(n*interval(r)*exponential(-beta*(v-(r+c)*STOP)) for n,v,r in loss)
        cost += interval(4*CEILING)*exponential(-beta*(4*LEFT-c*STOP))
        demand(cost.hi<interval(c).lo,"thermal budget")
        costs.append(dict(c=str(c),beta=str(beta),cost=cost.pair()))
    far = []
    last = STOP
    for l,r,c,e in SECTIONS:
        demand(l==last and 0<c<e,"field coverage")
        cert = certify(4,l,r,e,-4*FLOOR,1,delta=LEFT)
        z = interval(BETA*c)
        margin = z/(1+z)-15*exponential(-BETA*e)
        demand(margin.lo>0,"thermal gap")
        far.append(dict(c=str(c),check=cert,margin=margin.pair()))
        last = r
    cost = exponential(-26*gap)/(26*(1-exponential(-26*LEFT)))
    demand(cost.hi<interval(TINY).lo and 16*FLOOR*FLOOR*last>1,"tails")
    return dict(small=checks,costs=costs,large=far,ground_price=str(TINY),zero_cost=cost.pair())


def cell(family,a,b):
    trial_x = F("2.57")*(F(".4")-(a+b)/2)
    edge = F("2.57")*(F(".4")-a)+F(".00054")
    demand(0<trial_x<edge<STOP,"field scale")
    m,anchor = trial(a,b,trial_x)
    checks = []
    for d,y in zip((a,b),m,strict=True):
        checks.append([ground_above(d,edge,STOP,F(0),COLD-4*y),
                       ground_above(d,F(0),edge,F(0),PROBE-4*(y+PROBE_PRICE)),
                       *[ground_above(d,l,r,c,-4*y) for l,r,c,_ in SECTIONS]])
    d = I(interval(a).lo,interval(b).hi)
    lower,upper = interval(min(m)),interval(max(m)+PROBE_PRICE)
    z,q = exponential(-BETA*(a+F(".8"))),exponential(-BETA*a)
    thermal = z/(2*interval(a)*(1-q)*(1-q))
    gain = min((interval(y-1/(4*(d0+F(".8"))))-thermal).lo for d0,y in zip((a,b),m))
    demand(gain>0,"strictly positive trial gain")
    p = interval(edge)*upper
    beta = BETA*10/11
    cost = exponential(-beta*(a+F(".8")))/(interval(beta)*(1-exponential(-beta*a)))
    latent = 10*(cost+interval(edge*PROBE_PRICE))
    # Entropy is nonnegative. Bound each side separately by one forward secant.
    witness = LowStrip(family,d).arc(point(".125"))
    margins = dict(M=witness["M"]-upper,P=witness["P"]-p,Q=witness["Q"]-latent)
    demand(min(v.lo for v in margins.values())>0,"cooler maxima")
    return dict(delta=d.pair(),trial=anchor,x_max=str(edge),checks=checks,
                M=[fmt(lower.lo),fmt(upper.hi)],gain_min=fmt(gain),
                P_max=fmt(p.hi),abs_Q_max=fmt(latent.hi),
                margins={k:fmt(v.lo) for k,v in margins.items()})


def run(folder):
    demand(BETA==F(50,3) and interval(1/BETA).pair()==START.pair(),"cold onset")
    family = Family(folder)
    info = provenance(CODE,family.files)
    uniform = global_bands()
    rows = []
    edges = [LEFT+(RIGHT-LEFT)*i/COUNT for i in range(COUNT+1)]
    for a,b in zip(edges,edges[1:]):
        rows.append(cell(family,a,b))
        print(len(rows),COUNT,rows[-1]["margins"]["P"],flush=True)
    contiguous(rows,"delta",LOW.lo,LOW.hi)
    demand(info["hashes"]==provenance(CODE,family.files)["hashes"],"source drift")
    return dict(**info,passed=True,delta=LOW.pair(),T=["0",fmt(START.hi)],
                uniform=uniform,cells=rows,
                witness="T=.125, same Delta. No uniqueness or sign of Q claimed below T=.06.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
