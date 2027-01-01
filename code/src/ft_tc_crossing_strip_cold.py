"""Uniform cold strip by ground state concavity and excitation inertia."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, lcm
from pathlib import Path

from ft_tc_crossing_strip_local import (Family, Strip, CODE, DOMAIN, START, ONE, I,
                                        ZERO, point, box, demand, fmt)
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_rectangle import contiguous
from ft_tc_scale_field import provenance
from ft_tc_strong_cold import (BETA, graph, bareiss, exclude_zero, exponential,
                               interval, certify)

SOURCES = (*CODE,"crossing_strip_cold","strong_cold","low_peaks")
LEFT,RIGHT = map(F,DOMAIN.pair())
FLOOR,CEILING = F(".2084"),F(".21")
COUNT = 40
TINY = F("2e-15")
STOP = F(".008")
COLD,PROBE = F("7e-9"),F("8e-8")
PROBE_PRICE = F("5e-8")
SECTIONS = [(STOP,F(".02"),F("4e-9"),F("1.16")),
            (F(".02"),F(".06"),F("1.5e-7"),F("1.09")),
            (F(".06"),F("1.5"),F("1e-6"),F(".92"))]


@lru_cache(None)
def basis(n,invariant):
    """Reconstruct the two integer counts once. The new d grid is finer than 1/2000."""
    rows = []
    for a,b in zip(graph(n,invariant,F(0)),graph(n,invariant,F(1)),strict=True):
        demand(a[1:]==b[1:] and (b[0]-a[0]).denominator==1,"orbit graph")
        rows.append((a[0],int(b[0]-a[0]),a[1],a[2]))
    return rows


def determinant(n,d,x,energy,scale,invariant,inertia):
    demand(scale%lcm(5,d.denominator,2*x.denominator,
                                            energy.denominator)==0,"matrix scale")
    g = basis(n,invariant)
    mat = [[0]*len(g) for _ in g]
    for i,(constant,m,odd,links) in enumerate(g):
        mat[i][i] = int(scale*(constant+m*d-energy))
        f = int(scale*x/2) if odd else scale//2
        for j in links:
            mat[i][j] -= f
    return bareiss(mat,inertia)


@lru_cache(None)
def blocks(n):
    """Signed orbit bases for reflection and, on the 6-ring, a commuting half-turn."""
    dim = 1<<n
    flip = lambda i: int(format(i,"0"+str(n)+"b")[::-1],2)
    turn = lambda i: (i>>(n//2))|((i%(1<<(n//2)))<<(n//2))
    data = []
    for f in (1,-1):
        for r in ((1,-1) if n==6 else (1,)):
            index = {}
            used = set()
            count = 0
            for i in range(dim):
                if i in used:
                    continue
                images = [(i,1),(flip(i),f)]
                if n==6:
                    images += [(turn(j),s*r) for j,s in images]
                used.update(j for j,_ in images)
                signs = dict(images)
                if any(signs[j]!=s for j,s in images):
                    continue
                for j,s in signs.items():
                    index[j] = (count,s)
                count += 1
            data.append((count,index))
    demand(n in (5,6) and sum(m for m,_ in data)==dim,"symmetry decomposition")
    return data


def count(n,d,x,energy,ground=False):
    scale = lcm(5,d.denominator,2*x.denominator,energy.denominator)
    if ground or n==4:
        return determinant(n,d,x,energy,scale,ground,True)
    ground_rows = basis(n,False)
    total = 0
    for size,projector in blocks(n):
        mat = [[0]*size for _ in range(size)]
        for i,(p,s) in projector.items():
            base,m,odd,links = ground_rows[i]
            mat[p][p] += int(scale*(base+d*m-energy))
            v = int(scale*x/2) if odd else scale//2
            for j in links:
                if j in projector:
                    q,t = projector[j]
                    mat[p][q] -= s*t*v
        total += bareiss(mat,True)
    return total


def lowest(n,d,x):
    scale = 10**17
    a,b = -scale,-1
    demand(not count(n,d,x,F(-1),True) and count(n,d,x,F(-1,scale),True)>0,"ground range")
    while b-a>1:
        m = (a+b)//2
        if count(n,d,x,F(m,scale),True):
            b = m
        else:
            a = m
    return F(a,scale),F(b,scale)


def ground_above(d,l,r,intercept,slope):
    """Check E_4(d,x)>intercept+slope*x on l<=x<=r, x>0."""
    m = (l+r)/2
    demand(not count(4,d,m,intercept+slope*m,True),"ground sample")
    n = len(basis(4,True))
    den = lcm(10,d.denominator,intercept.denominator,slope.denominator)
    v = [determinant(4,d,F(j),intercept+slope*j,den,True,False) for j in range(n+2)]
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
    witness = Strip(family,d).arc(point(".125"))
    margins = dict(M=witness["M"]-upper,P=witness["P"]-p,Q=witness["Q"]-latent)
    demand(min(v.lo for v in margins.values())>0,"cooler maxima")
    return dict(delta=d.pair(),trial=anchor,x_max=str(edge),checks=checks,
                M=[fmt(lower.lo),fmt(upper.hi)],gain_min=fmt(gain),
                P_max=fmt(p.hi),abs_Q_max=fmt(latent.hi),
                margins={k:fmt(v.lo) for k,v in margins.items()})


def run(folder):
    demand(BETA==F(50,3) and interval(1/BETA).pair()==START.pair(),"cold onset")
    family = Family(folder)
    info = provenance(SOURCES,family.files)
    uniform = global_bands()
    rows = []
    edges = [LEFT+(RIGHT-LEFT)*i/COUNT for i in range(COUNT+1)]
    for a,b in zip(edges,edges[1:]):
        rows.append(cell(family,a,b))
        print(len(rows),COUNT,rows[-1]["margins"]["P"],flush=True)
    contiguous(rows,"delta",DOMAIN.lo,DOMAIN.hi)
    demand(info["hashes"]==provenance(SOURCES,family.files)["hashes"],"source drift")
    return dict(**info,passed=True,delta=DOMAIN.pair(),T=["0",fmt(START.hi)],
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
