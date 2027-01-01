"""Gaussian majorants/minorants of the full field, at Delta=.30."""
from ft_tc_scaleup_pressure import (I, S, ONE, ZERO, point, hi, lo, box, power,
                                   positive, suggest, demand, fmt, NEAR, FAR)
from ft_tc_strong_size_kernel import decay, PI_ROOT, quantum, RING

SPLIT=point(".007")
LEFT=point(".16")
RIGHT=point(".22")
INNER=point(".013")
C0=point(".00053")
C1=point(".00069")
B0=point(".0014")
B1=point(".0044")
EXTRA=point("3.5e-7")
START=10**7


def series(a,b):
    """Enclose exp(a x + b) on [0,.45], last entry absorbs the tail."""
    z=[b.exp()]
    for j in range(1,31):
        z.append(z[-1]*a/j)
    r=a*NEAR/32
    demand(a.lo>=0 and r.hi<S,"exponential tail")
    z.append(I(0,(z[-1]*a/31/(1-r)).hi))
    return z


def plus(a,b):
    return [(a[j] if j<len(a) else ZERO)+(b[j] if j<len(b) else ZERO)
            for j in range(max(len(a),len(b)))]


def mul(a,b):
    z=[ZERO]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            z[i+j]+=x*y
    return z


def minor(p,m,l,x0):
    # q(Y) >= q(Y0) - 11 beta B0 (x-x0)^2 Y0^11
    demand((p.r+p.s*RIGHT).hi<(-p.beta*(l+B0*power(RIGHT-LEFT,2))).exp().lo and
           LEFT.lo<x0.lo<=x0.hi<RIGHT.hi,"monotone polynomial minorant")
    q=p.polynomial(m,l,False)
    dx=[-x0,ONE]
    z=mul(mul(dx,dx),series(11*p.beta*m,-11*p.beta*l))
    return positive(plus(q,[-11*p.beta*B0*a for a in z]),LEFT,RIGHT)


def major(p,m,u,x0=None):
    # Tr K^8(K-c)^2(K-Y) >= 0 implies lambda >= Y.
    c=[-p.r,-p.s]
    w=p.W
    def line(n):
        return plus(w[n+2],plus(mul(c,[2*y for y in w[n+1]]),mul(mul(c,c),w[n])))
    a=series(p.beta*m,-p.beta*u)
    if x0 is not None:
        # exp(-d) <= 1-d+d^2/2 for d>=0
        d=mul([-x0,ONE],[-x0,ONE])
        d=[v*p.beta*B1 for v in d]
        a=mul(a,plus([ONE],plus([-z for z in d],[z/2 for z in mul(d,d)])))
    q=plus(line(9),mul([-z for z in a],line(8)))
    if x0 is None:
        demand(not u.mag() and not q[0].sign(),"vacuum cancellation")
        return positive(q[1:],ZERO,SPLIT)
    demand((x0-INNER).lo>=LEFT.hi and (x0+INNER).hi<=RIGHT.lo,"ordered core")
    return positive(q,x0-INNER,x0+INNER)


def validate(c,m,j,l,u):
    cells=0
    if j==-1:
        demand(not l.mag() and not u.mag(),"cold well")
        cells+=c.floor(lo(m)-C0,ZERO,ZERO,SPLIT,False)
        cells+=major(c,hi(m)-C1,ZERO)
        cells+=c.floor(lo(m),EXTRA,SPLIT)
    else:
        x,_=suggest(c,m)
        cells+=minor(c,lo(m),l,x)
        cells+=major(c,hi(m),u,x)
        cells+=c.floor(lo(m),l+EXTRA,ZERO,LEFT,False)
        cells+=c.floor(lo(m),l+EXTRA,RIGHT)
    return cells


def constants(tau,st,sw,M):
    from ft_tc_scaleup_pressure import TEMP
    from ft_tc_scale_field import pm
    t=TEMP+pm(tau+st)
    om=ONE+pm(sw)
    demand(t.lo>S//6 and t.hi<point(".18").hi and M.hi<S//4 and
           sw.hi<=point(".0001").hi and quantum(t).lo>0 and
           ((ONE-sw)*M).lo>=point(".22").hi and (FAR*power(point(".16"),2)).lo>=S//16,
           "normalization setup")
    # The half-line beyond H=1.6 has slope >=2*.22*1.6-.5>.20.
    demand(power(point("1.6"),2).lo==FAR.hi and
           (2*point(".22")*point("1.6")-point(".5")).lo>point(".20").hi,"large h")
    # Keep the interval [-2,2] after Gaussian scaling.
    demand((START*C1*SPLIT/t).lo>=4*S and (START*B1*INNER*INNER/t).lo>=4*S,
           "inner sides")
    fraction=lo(1-decay(4*ONE))
    c0=om/t/(1-(-om/t).exp())
    pre=t*(M/om).sqrt()
    lower=lo(pre*c0*fraction)
    upper=hi(pre*(om/(2*t)).exp()*RING)
    demand((START*EXTRA/t).lo>S,"decreasing exterior")
    tail=hi((2*FAR.sqrt()+2*t/(START*point(".20")))*(START/t).sqrt()
            *decay(START*EXTRA/t)/PI_ROOT)
    # Needed for shot tails: the exterior with half its gap is below
    # either normalized core integral upper bound, which exceeds one.
    demand(((2*FAR.sqrt()+2*t/(START*point(".20")))*(START/t).sqrt()
            *decay(START*EXTRA/(2*t))/PI_ROOT).hi<S,"shot exterior")
    out=[]
    for b,B in ((C0,C1),(B0*LEFT,B1*RIGHT)):
        kl=lo(lower/B.sqrt())
        ku=hi(upper*(1/b.sqrt()+tail))
        price=next(i*ONE/100 for i in range(1,600) if (kl*(i*ONE/100).exp()).lo>ku.hi)
        out.append(dict(Klo=fmt(kl.lo),Khi=fmt(ku.hi),log_ratio=fmt(price.hi)))
    return out
