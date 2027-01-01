"""Cold upper and lower bounds from d=.3995 to the zero-T endpoint."""
import argparse
from fractions import Fraction as F
from pathlib import Path

from ft_tc_crossing_strip_edge_local import EdgeStrip, EDGE
from ft_tc_crossing_strip_edge_quartic import band
from ft_tc_crossing_strip_cold import (SOURCES, Family, START, ONE, I, ZERO, point, demand, fmt,
                                       write, pair, contiguous, provenance, BETA, exponential,
                                       interval, certify, TINY, STOP, COLD, PROBE, PROBE_PRICE,
                                       SECTIONS, count, lowest, ground_above)
CODE = (*SOURCES,"crossing_strip_edge_cold","crossing_strip_edge_quartic",
        "crossing_strip_edge_local","crossing_strip_shift")
LEFT,RIGHT = map(F,EDGE.pair())
FLOOR,CEILING = F(".2083"),F(".21")
SEAM = F(".39985")
COUNT = 50


def trial(a,b,x):
    """Affine lower support for R on every 0<=T<=.06."""
    mid = (a+b)/2
    e5 = [lowest(5,d,x) for d in (a,b)]
    left,center,right = (lowest(6,d,x) for d in (a,mid,b))
    defect = 2*center[1]-left[0]-right[0]
    demand(defect>=0,"concavity")
    m = [(p[0]-q[1]-defect-TINY)/x for p,q in zip(e5,(left,right))]
    demand(FLOOR<min(m)<=max(m)<CEILING-PROBE_PRICE,"price")
    # Lower thresholds for the full five-spin tail, upper for twelve six-spin states.
    lo,hi = F(".8")+a,F(".8")+b
    low = [(1,F("-1.252")*x),(2,F("-.679")*x),(2,F(".245")*x),
           (5,F("1.595")-hi),(21,F("1.968")-hi)]
    high = [(1,F("-1.23")*x),(2,F("-.818")*x),(2,F(".012")*x),
            (1,F(".431")*x),(6,F("1.605")-lo)]
    price = 2*x*(b-a)
    counts = []
    rank = 1
    for n,s in low:
        z = e5[1][1]+lo+s
        j = count(5,a,x,z+price)
        demand(z>1 and j<=rank,"lower excitation "+str((a,n,s,j)))
        counts.append(j)
        rank += n
    demand(rank==32,"five-spin multiplicities")
    rank = 1
    for n,s in high:
        z = left[0]+hi+s
        j = count(6,b,x,z-price)
        rank += n
        demand(z-price-(b-a)>1 and j>=rank,"upper excitation "+str((a,n,s,j)))
        counts.append(j)
    demand(rank==13,"six-spin multiplicities")
    edges = [interval(BETA+(26-BETA)*j/64) for j in range(65)]
    margins = []
    for l,r in zip(edges,edges[1:]):
        beta = I(l.lo,r.hi)
        def norm(groups):
            return sum(n*(-beta*interval(s)).exp() for n,s in groups)
        y,z = (-beta*interval(a)).exp(),(-beta*interval(lo)).exp()
        u,v = norm(low),norm(high)
        margins.append((v-u-(1+z*u)/(1-y)).lo)
    demand(min(margins)>0,"thermal lower bound")
    return m,dict(x=str(x),m=[str(v) for v in m],defect=str(defect),
                  E5=[[str(v) for v in row] for row in e5],
                  E6=[[str(v) for v in row] for row in (left,center,right)],
                  inertia=counts,thermal=fmt(min(margins)))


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



def tangent(a,b):
    """A global lower price from the zero-field linear response alone."""
    center = F(".8")+(a+b)/2
    m = [(2*center-F(".8")-y)/(4*center*center) for y in (a,b)]
    demand(FLOOR<min(m)<=max(m)<CEILING-PROBE_PRICE,"tangent price")
    return m,dict(tangent=str(center-F(".8")),m=[str(v) for v in m])


def cell(family,a,b):
    demand(a<b<=SEAM or SEAM<=a<b,"support seam")
    if b<=SEAM:
        trial_x = F("2.57")*(RIGHT-(a+b)/2)
        edge = F("2.57")*(RIGHT-a)+F(".00056")
        demand(0<trial_x<edge<STOP,"field scale")
        m,anchor = trial(a,b,trial_x)
    else:
        edge = F("2.57")*(RIGHT-a)+F(".00061")
        demand(0<edge<STOP,"tangent scale")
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
    witness = EdgeStrip(family,d).arc(point(".125"))
    margins = dict(M=witness["M"]-upper,P=witness["P"]-p,Q=witness["Q"]-latent)
    demand(min(v.lo for v in margins.values())>0,"cooler maxima")
    return dict(delta=d.pair(),trial=anchor,x_max=str(edge),checks=checks,
                M=[fmt(lower.lo),fmt(upper.hi)],
                P_max=fmt(p.hi),abs_Q_max=fmt(latent.hi),
                margins={k:fmt(v.lo) for k,v in margins.items()})


def run(folder):
    demand(BETA==F(50,3) and interval(1/BETA).pair()==START.pair(),"cold onset")
    family = Family(folder)
    info = provenance(CODE,family.files)
    uniform = global_bands()
    signs = pair(band())
    zero = ground_above(RIGHT,0,STOP,F(0),-1/(RIGHT+F(".8")))
    demand(zero[0]==3,"sextic order")
    rows = []
    edges = [LEFT+(RIGHT-LEFT)*i/COUNT for i in range(COUNT+1)]
    for a,b in zip(edges,edges[1:]):
        rows.append(cell(family,a,b))
        print(len(rows),COUNT,rows[-1]["margins"]["P"],flush=True)
    contiguous(rows,"delta",EDGE.lo,EDGE.hi)
    demand(info["hashes"]==provenance(CODE,family.files)["hashes"],"source drift")
    return dict(**info,passed=True,delta=EDGE.pair(),T=["0",fmt(START.hi)],
                uniform=uniform,sextic=zero,quartic=signs,cells=rows,
                witness="T=.125, same Delta. No uniqueness or sign of Q claimed below T=.06.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
