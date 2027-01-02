"""High-temperature connection from two short periodic traces, without peak fits."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path

from ft_tc_return_nodes import (
    CODE, ORDER, SOURCE, ROOT, roots, at, centre, inputs, pt, I, S, ONE, ZERO, power,
    pm, zero, demand, exp, fmt, provenance, write,
)
from ft_tc_crossing_fredholm import taylor_exp
from ft_tc_strong_chart import Local, isolate
from ft_tc_strong_moments import _known
from ft_tc_crossing_strip_cold import SOURCES, ground_above
from ft_tc_scale_field import weights, dot, box
from ft_tc_upper_bounds import tail, enclose
from ft_tc_upper_join import verified
from ft_tc_rectangle import derivative, contiguous

VERSION = tuple(dict.fromkeys([*CODE, *SOURCES, "return_hot"]))
D, U = pt(".3925"), pt(".0025")
B, W = pt("5.42"), pt(".1")
NB, ND = 32, 16
RB, RD = F(4), F(32)
HR, HC = pt(".50"), pt(".47")
DOMAIN = box([".39", ".395"])
RANGE = box([".1818", ".1875"])
PROBE, CUT, LARGE, STOP = map(pt, (".008", ".008", ".017", ".06"))
BRIDGE = ROOT / "results/runs/2027-01-02-ft-tc-excess/outer/bridge.json"
COLD = ROOT / "results/runs/2027-01-02-ft-tc-return/ice/cold.json"


def budget():
    """Two one-variable Bernstein ellipses, holding the other axis real."""
    left, right = pt("5.2"), pt("5.64")
    base = pt(".34")
    demand(ORDER == 22 and (RANGE.inv()-B).mag() < W.lo, "beta range")
    demand((B-W*17/8).lo >= left.lo and (B+W*17/8).hi <= right.hi and
           (D-U*1025/64).lo >= base.lo and RB == 4 and RD == 32, "ellipses")
    complex_chart = isolate(left, right, HC, base)
    real_chart = isolate(left, right, HR, I(DOMAIN.lo))
    demand((RANGE.inv()-W).lo >= left.lo and (RANGE.inv()+W).hi <= right.hi, "beta disks")
    q = exp(-left*base)
    demand((pt(".03")*(pt(".97")-q)-exp(-left*(base+pt(".8")))).lo > 0, "zero root")
    total = exp(16*STOP/(HC*HC)) + 256*exp(4*right*STOP.sqrt())/power(pt(".97"), 8)
    demand(total.hi < 100000*S, "trace bound")
    y = 4*right*STOP.sqrt()
    ratio = y*y/(2*ORDER+3)/(2*ORDER+4)
    demand(ratio.hi < S, "flip tail")
    flip = 256*power(y, 2*ORDER+2)/factorial(2*ORDER+2)/(1-ratio)
    price = flip+enclose(tail(NB,RB,10**5)+2*NB*tail(ND,RD,10**5))
    return dict(real=real_chart, complex=complex_chart, maximum=fmt(total.hi),
                flip=fmt(flip.hi), price=fmt(price.hi))


def trace_pair(b,d):
    lam,rho = zero(b,d)
    dc = centre(d)
    demand((d-I(dc.numerator*S//dc.denominator)).mag() < 100, "roundoff")
    traces = []
    for n in (7,8):
        values = [v*I(S-12800,S+12800) for v in at(n,b,dc,lam)[0]]
        demand(not (values[0]-1-power(rho,n)).sign(), "classical trace")
        traces.append(values)
    p,q,log = [ONE],[rho],[ZERO]
    for k in range(1,7):
        l,u = [(v[k]-_known(p,n)-_known(q,n))/n
               for n,v in zip((7,8),traces,strict=True)]
        p.append((u-rho*l)/(1-rho))
        q.append((l-u)/(power(rho,6)*(1-rho)))
        log.append(p[k]-sum((i*log[i]*p[k-i] for i in range(1,k)),ZERO)/k)
    spin = [-v/b for v in log[1:]]
    ref = taylor_exp(8*log[1],ORDER)
    return spin+[a-z for a,z in zip(ref[1:],traces[1][1:],strict=True)]


@lru_cache(None)
def transform(order):
    return list(zip(*(weights(x)[:order] for x in roots(order)),strict=True))


def coefficients(values):
    n = len(values)
    return [dot(w,values)*(2 if i else 1)/n for i,w in enumerate(transform(n))]


def table():
    data = []
    for y in roots(ND):
        line = [trace_pair(B+W*x,D+U*y) for x in roots(NB)]
        data.append([coefficients(col) for col in zip(*line,strict=True)])
        if len(data)%4==0:
            print("hot nodes",len(data),flush=True)
    return [[coefficients(row) for row in zip(*col,strict=True)]
            for col in zip(*data,strict=True)]


@lru_cache(None)
def response_error(k,j):
    cap = F(2)/(F("5.2")*F(".47")**(2*k))
    rem = tail(NB,RB,cap,j)+2*NB**(1+2*j)*tail(ND,RD,cap)
    return enclose(rem/F(".1")**j)


def reduce_beta(data,t):
    z = weights((t.inv()-B)/W)[:NB]
    def reduce(line,j):
        seq = derivative(line) if j else line
        return dot(z,seq)/power(W,j)
    spin = [[[reduce(seq,j) for seq in zip(*col,strict=True)] for j in (0,1)]
            for col in data[:6]]
    ring = [[reduce(seq,0) for seq in zip(*col,strict=True)] for col in data[6:]]
    return t,spin,ring


def branch(reduced,d):
    t,series,ring = reduced
    b = t.inv()
    u = weights((d-D)/U)[:ND]
    c = Local.__new__(Local)
    c.a,c.h,c.t = [],HR,t
    c.radius = [2*t,2*(1+b/W)]
    for k,(line,db) in enumerate(series,1):
        a = dot(line,u)+pm(response_error(k,0))
        g = dot(db,u)+pm(response_error(k,1))
        c.a.append([a,-b*b*g])
    return c,[dot(line,u) for line in ring]


def horner(v,x):
    y = ZERO
    for a in reversed(v):
        y = y*x+a
    return y


def limits(reduced,d,cost):
    c,ring = branch(reduced,d)
    ends = list(map(pt,(".017",".021",".026",".034",".045",".06")))
    demand((ends[0].lo,ends[-1].hi)==(LARGE.lo,STOP.hi), "outer coverage")
    margins = [horner(ring,I(l.lo,r.hi))*l-cost for l,r in zip(ends,ends[1:])]
    # The polynomial is the reference exponential minus the trace increment, divided by x.
    far = min(v.lo for v in margins)
    demand(far>0,"eight-site tail "+fmt(far))
    edges = list(map(pt,(".008",".01",".012",".014",".016",".017")))
    demand((edges[0].lo,edges[-1].hi)==(CUT.lo,LARGE.hi), "inner coverage")
    slope = max(c.val(I(l.lo,r.hi),1).hi for l,r in zip(edges,edges[1:]))
    v = c.val(I(0,CUT.hi),2)
    demand(slope<0 and v.hi<0,"derivatives "+str((fmt(slope),fmt(v.hi))))
    start = -c.a[1][0]
    cap = min(CUT.hi,max(0,(-start/v).hi))
    x = I(0,cap)
    p = x*c.val(x)
    q = x*c.t*c.val(x,0,1)
    return dict(T=c.t.pair(),ring_margin=fmt(far),slope_max=fmt(slope),Rxx=v.pair(),
                x_max=fmt(cap),P_max=fmt(p.hi),abs_Q_max=fmt(q.mag()))


def compare(cold,reduced,price):
    d = box(cold["delta"])
    cells = [limits(block,d,price) for block in reduced]
    contiguous(cells,"T",RANGE.lo,RANGE.hi)
    p = max(pt(v["P_max"]).hi for v in cells)
    q = max(pt(v["abs_Q_max"]).hi for v in cells)
    # At T=0, a four-ring ground bound excludes all fields below the probe.
    x = F(PROBE.lo,S)
    low = list(map(F,cold["trial"]["m"]))
    checks = [ground_above(F(t),F(0),x,F(0),-4*m)
              for t,m in zip(cold["delta"],low,strict=True)]
    floor = enclose(min(low)*x)
    demand(floor.lo>p and PROBE.lo==PROBE.hi,"zero-temperature comparison")
    return dict(delta=d.pair(),P_max=fmt(p),abs_Q_max=fmt(q),
                P0_min=fmt(floor.lo),cold_checks=checks,cells=cells)


def run():
    paths = [COLD,BRIDGE,*inputs(SOURCE,"strong",8)[-4:]]
    audit = provenance(VERSION,paths)
    cold,far = verified(COLD),verified(BRIDGE)
    demand(cold["passed"] and cold["delta"]==DOMAIN.pair() and cold["T"][0]=="0",
           "zero-temperature source")
    demand(far["passed"] and far["T"]==["1/6","3/16"] and
           6*RANGE.lo>=S and 16*RANGE.hi<=3*S and
           any(z["delta"]==DOMAIN.pair() and pt(z["x_min"]).hi<=STOP.lo
               for z in far["parts"]), "outer source")
    checks = budget()
    data = table()
    edges = [RANGE.lo,pt(".1837").lo,pt(".1856").lo,RANGE.hi]
    blocks = [reduce_beta(data,I(l,r)) for l,r in zip(edges,edges[1:])]
    rows = [compare(v,blocks,pt(checks["price"])) for v in cold["rows"]]
    contiguous(rows,"delta",DOMAIN.lo,DOMAIN.hi)
    demand(provenance(VERSION,paths)["hashes"]==audit["hashes"], "input drift")
    return dict(**audit,passed=True,delta=DOMAIN.pair(),T=RANGE.pair(),
                NB=NB,ND=ND,order=ORDER,probe=fmt(PROBE.lo),x_max=fmt(STOP.hi),
                disks=checks,rows=rows,
                scope="All maximizers. Q bounds only, no interior heat comparison.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    path = parser.parse_args().output
    demand(not path.exists(),"preserve output")
    write(path,run())
