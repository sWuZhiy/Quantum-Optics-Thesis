"""A unique stationary normal instability for the entire thermal axis.

t=.8/T, z=Delta/.8. Separate t>=10 analytically. Near the maximum
also cover the quartic sign using a continuous tube, not discrete samples.
"""
import argparse
from functools import lru_cache
from pathlib import Path
from ft_tc_enclosure import I, ONE, S, ZERO, Jet, fmt, scaled, _exp
from ft_tc_open_trace import demand
from ft_tc_global_report import write
from ft_tc_scale_field import provenance

E = I(scaled(".8"))
TOP = I(scaled(".55"))
ALL = I(0,10*S)
CUT = I(scaled("2.5"),5*S)
NAMES = ("enclosure","open_trace","scale_field","global_report","crossing_atlas")


def mid(x):
    return I((x.lo+x.hi)//2)


def pm(a):
    return I(-a.mag(),a.mag())


def split(v):
    m = mid(v).lo
    return I(v.lo,m),I(m,v.hi)


def hull(a,b):
    return I(min(a.lo,b.lo),max(a.hi,b.hi))


def both(a,b):
    return I(max(a.lo,b.lo),min(a.hi,b.hi))


@lru_cache(maxsize=4096)
def divided(y):
    """(1-exp(-y))/y and first two derivatives at a point."""
    if y==0:
        return ONE,-ONE/2,ONE/3
    if y>scaled(".001"):
        v = _exp(-y)
        a = (1-v)/I(y)
        b = (v-a)/I(y)
        return a,b,(-v-2*b)/I(y)
    def term(j):
        q = ZERO
        for i in range(24,-1,-1):
            q = ONE/(i+1+j)-q*I(y)/(i+1)
        return (q+I(-1,1))*(-1)**j
    return tuple(term(j) for j in range(3))


def kernel(x):
    (a,b,c),(u,v,w) = divided(x.v.lo),divided(x.v.hi)
    d = I(b.lo,v.hi)
    return Jet(I(u.lo,a.hi),d*x.d,I(w.lo,c.hi)*x.d*x.d+d*x.dd)


def stationary(t,z,dt=ONE,dz=ZERO):
    """4*.8*alpha. Stable even at z=0 and large positive t."""
    a = Jet(t,dt)
    b = Jet(z,dz)
    u = (-a*b).exp()
    p = (-a*(1+b)).exp()
    w = 1-u
    g = (w*w+4*p).sqrt()
    ell = (w+g)/2
    r = p/ell
    h = 1/(1+b)
    q = a*kernel(a*b)-2*h+(b*u*u/ell-r*(2-b))/(1-b*b)
    return h+2*p*q/(g*(1+r)*(1+r))


def scaled_deriv(t,z):
    """d/dt after dividing by the strictly positive prefactor 2p/(g(1+r)^2)."""
    u = (-t*z).exp()
    p = (-t*(1+z)).exp()
    w = 1-u
    g = (w*w+4*p).sqrt()
    ell = (w+g)/2
    r = p/ell
    y = z*u
    r1 = -r*((1+z)*ell+y)/g
    ell1 = ell*(y-(1+z)*r)/g
    v = z*u*u/ell
    v1 = -v*(2*z+ell1/ell)
    h = (1+z)+(ell1+r1)/g+2*r1/(1+r)
    c = 1-z*z
    j = t*kernel(Jet(t*z)).v-2/(1+z)+(v-r*(2-z))/c
    return u+(v1-r1*(2-z))/c-h*j


def cold():
    a = I(scaled(".477"))
    e = ONE/10
    r = (-I(5*S)).exp()
    derivative = r*(1+TOP+e)
    demand((ONE/2-2*derivative-a).lo>0,"cold rate")
    k = 1-TOP*TOP
    demand((2*r/k).hi<scaled(".02"),"cold penalty")
    # Max_{0<=z<=.55}(1-3z)/2 <= 1/2.
    cost = I(scaled(".104"))
    demand(((e/2+2*derivative)/k).hi<cost.lo,"cold derivative")
    reserve = I(scaled("2.04"))
    demand(reserve.lo>(2+I(scaled(".02"))*(1+TOP)).hi,"cold reserve")
    gap = [a*((1-e)*(1+1/TOP)-reserve)-e-cost]
    for u in (e,ONE):
        gap.append(a*(10*u.sqrt()+1-u-reserve)-u-cost)
    demand(min(v.lo for v in gap)>0,"cold sign")
    return [w.pair() for w in gap]


def evaluate(t,z):
    try:
        v = scaled_deriv(t,z)
        if v.sign():
            return v.sign()
        if t.lo>=CUT.lo and t.hi<=CUT.hi:
            s = stationary(t,z)
            if s.dd.hi<0:
                return 2
            if s.d.sign():
                return s.d.sign()
    except ZeroDivisionError:
        pass
    return 0


def cover():
    """Signs are + below the strip, - above, and every stationary point is strict."""
    count = [0,0,0]
    depth = 0
    def rec(t,z,level,side):
        nonlocal depth
        c = evaluate(t,z)
        if c and (side==0 or c==side):
            count[c if c>0 else 0]+=1
            depth = max(depth,level)
            return
        demand(level<40,"refine stationary cover")
        if (t.hi-t.lo)>(8+t.hi//S)*(z.hi-z.lo):
            for a in split(t): rec(a,z,level+1,side)
        else:
            for b in split(z): rec(t,b,level+1,side)
    for v,side in ((I(0,CUT.lo),1),(CUT,0),(I(CUT.hi,ALL.hi),-1)):
        rec(v,I(0,TOP.hi),0,side)
    return dict(negative=count[0],positive=count[1],concave=count[2],depth=depth)


def run():
    return dict(**provenance(NAMES,[]),passed=True,cold_margins=cold(),cover=cover(),
                range=["0","0.44"],stationary=CUT.pair(),
                scope="Unique maximum of alpha at fixed longitudinal field; T positive.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    result = run()
    print(result["cover"])
    write(args.output,result)
