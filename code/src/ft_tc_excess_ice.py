"""Thermal population bounds for all T <= 1/16 in the lower strip."""
import argparse
from pathlib import Path
from ft_tc_excess_cold import (CODE, F, FLOOR, CEILING, TINY, PROBE_PRICE, lowest, count,
    ground_above, interval, point, I, fmt, demand, exponential, certify, provenance, write,
    contiguous)
from ft_tc_excess_lower import check_station, SPAN, Lower, Anchored, pair, verified, ROOT
from ft_tc_crossing_strip_cold import determinant, basis, exclude_zero
from math import lcm, factorial

BASE = ROOT/"results/runs/2027-01-02-ft-tc-excess"
LEFT,RIGHT = map(F,SPAN.pair())
BETA = F(16)
PRICE = F(".19")
STOP = F(".018")
MIN = F(".0065")
COST = F("1.02e-8")
COUNT = 160
SECTIONS = [(STOP,F(".025"),F("1e-8"),F("1.15")),
            (F(".025"),F(".06"),F("8e-8"),F("1.09")),
            (F(".06"),F("1.5"),F("1e-6"),F(".92"))]
NAMES = (*CODE,"excess_lower","excess_ice")


def uniform():
    gap = F(".8")+LEFT
    rates = [(1,1,F("1.26")),(2,2,F(".685")),(4,2,F("-.248"))]
    first = [certify(5,MIN,STOP,gap,-r-5*FLOOR,i,delta=LEFT) for i,n,r in rates]
    price = F(".004")
    demand(price>=5*(RIGHT-LEFT)/4 and gap-STOP*(F("1.27")+5*CEILING)>1,"excitation")
    rest = [(6,5,F("1.58")),(11,21,F("1.89"))]
    higher = [certify(5,MIN,STOP,e,-5*FLOOR,i,delta=LEFT) for i,n,e in rest]
    # Contributions with absolute floors e use d <= RIGHT.
    bounds = []
    for j in range(40):
        a = BETA+F(j,4)
        b = a+F(1,4)
        y = b*STOP
        z = exponential(-a*gap)
        v = sum(n*(exponential(y*(r+price))-1) for i,n,r in rates)/interval(y)
        v += (sum(n*exponential(-a*(e-RIGHT-F(".8"))) for i,n,e in rest)+5*z)/interval(a*MIN)
        r = interval(COST)+z*(interval(5*PRICE)-v)
        demand(r.lo>0,"thermal allowance "+str((j,v.pair())))
        bounds.append([fmt(v.hi),fmt(r.lo)])
    demand(31*exponential(-26*(gap-F("1.27")*STOP)).hi<interval(26*MIN*COST).lo,
           "deep cold cost")
    far = []
    last = STOP
    for l,r,c,e in SECTIONS:
        demand(l==last,"far coverage")
        last = r
        cert = certify(4,l,r,e,-4*FLOOR,1,delta=LEFT)
        z = interval(BETA*c)
        margin = z/(1+z)-15*exponential(-BETA*e)
        demand(margin.lo>0,"far gap")
        far.append(dict(c=str(c),check=cert,margin=margin.pair()))
    demand(16*FLOOR**2*SECTIONS[-1][1]>1 and
           (exponential(-26*gap)/(26*(1-exponential(-26*LEFT)))).hi<interval(TINY).lo,
           "tails")
    exc = certify(4,0,STOP,F("1.15"),-4*FLOOR,1,delta=LEFT)
    return dict(first=first,higher=higher,bounds=bounds,far=far,secant=exc)

def ground5(d,l,r,intercept,slope):
    """Check E_5(d,x)>intercept+slope*x on l<=x<=r, x>0."""
    m = (l+r)/2
    demand(not count(5,d,m,intercept+slope*m,True),"ground sample")
    n = len(basis(5,True))
    den = lcm(10,d.denominator,intercept.denominator,slope.denominator)
    v = [determinant(5,d,F(j),intercept+slope*j,den,True,False) for j in range(n+2)]
    poly,factor = [0]*(n+1),[1]
    for j in range(n+1):
        p,q = divmod(v[0],factorial(j))
        demand(q==0,"forward difference")
        for k,c in enumerate(factor):
            poly[k] += c*p
        v = [b-a for a,b in zip(v,v[1:])]
        factor = [a-j*b for a,b in zip([0]+factor,factor+[0])]
    demand(v==[0] and any(poly),"degree")
    order = 0
    while poly[0]==0:
        order += 1
        poly.pop(0)
    cells,depth = exclude_zero(poly,l,r)
    return [order,cells,depth]

def trial(a,b,x):
    """Affine lower support for R on every 0<=T<=1/16."""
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
           (5,F("1.583")-hi),(21,F("1.91")-hi)]
    high = [(1,F("-1.212")*x),(2,F("-.808")*x),(2,F(".012")*x),
            (1,F(".42")*x),(6,F("1.611")-lo)]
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
        w = beta*interval(PRICE*x)
        demand((w*z).hi<point(".00001").lo,"small price")
        margins.append((v-u-(1+z*u)*(1/(1-y)+w*(1+z/(1-y))/(1-z*w))).lo)
    demand(min(margins)>0,"thermal lower bound")
    return m,dict(x=str(x),m=[str(v) for v in m],defect=str(defect),
                  E5=[[str(v) for v in row] for row in e5],
                  E6=[[str(v) for v in row] for row in (left,center,right)],
                  inertia=counts,thermal=fmt(min(margins)))


def trial_cell(i):
    a,b = [LEFT+(RIGHT-LEFT)*j/COUNT for j in (i,i+1)]
    x = F("2.555")*(F(".4")-(a+b)/2)
    edge = F("2.555")*(F(".4")-a)+F(".000535")
    demand(MIN<=edge<=STOP and 0<x<edge,"range")
    m,anchor = trial(a,b,x)
    checks = []
    for d,y in zip((a,b),m,strict=True):
        checks.append([ground5(d,edge,STOP,F(0),COST-5*y),
                       ground_above(d,F(0),edge,F(0),-4*(y+PROBE_PRICE)),
                       *[ground_above(d,l,r,c,-4*y) for l,r,c,_ in SECTIONS]])
    return a,b,x,edge,m,anchor,checks


def cell(family,i):
    a,b,x,edge,m,anchor,checks = trial_cell(i)
    d = I(interval(a).lo,interval(b).hi)
    # Pressure upper bound at 1.1*T from the entire four-spin partition function.
    bp = BETA*10/11
    slack = 15*exponential(-bp*F("1.15"))/interval(4*bp)
    p = interval(edge*(max(m)+PROBE_PRICE))+slack
    q = 10*(interval(edge*PROBE_PRICE)+slack)
    z = Lower(family,d)
    r = check_station(z,point(".125"))
    h = check_station(z,point(".15"))
    demand(r["P"].lo>p.hi and h["Q"].lo>q.hi,"peak margins "+str(i))
    # Keep the witness order parameter and the bounds separately.
    return dict(delta=d.pair(),edge=str(edge),trial=anchor,checks=checks,
                P_max=fmt(p.hi),abs_Q_max=fmt(q.hi),P125=r["P"].pair(),Q150=h["Q"].pair())


def run():
    f = Anchored()
    bounds = uniform()
    rows = []
    for i in range(COUNT):
        rows.append(cell(f,i))
        if i%16==0:
            print(i,flush=True)
    contiguous(rows,"delta",SPAN.lo,SPAN.hi)
    return dict(**provenance(NAMES,f.files),passed=True,T=["0","0.0625"],
                delta=SPAN.pair(),uniform=bounds,rows=rows,
                scope="Compare every lower-temperature maximum to the two fixed witnesses. "
                      "Witnesses require separate far-field verification.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
