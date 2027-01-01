"""Exclusion and sublevel witnesses without a saddle-point approximation."""
from ft_tc_crossing_fredholm import (I, ONE, ZERO, S, pt, mid, power, exp, upper, lower,
                                      demand, series, diff, fmt)


def shift(co,z):
    a = list(co)
    for k in range(len(a)-2,-1,-1):
        for j in range(k,len(a)-1):
            a[j] += z*a[j+1]
    return a


def positive(co,l,r,depth=48):
    """Prove strict positivity on [l,r] by subdivision and interval Horner."""
    demand(0<=l.lo==l.hi<r.lo==r.hi, "point ends")
    def step(row,b,k):
        value = row[-1].lo
        for a in row[-2::-1]:
            value = a.lo+min(value,0)*b.hi//S
        if value>0: return 1
        demand(k>0 and row[0].lo>0, "polynomial not separated")
        half = upper(b/2)
        return step(row,half,k-1)+step(shift(row,half),half,k-1)
    return step(shift(co,l) if l.lo else co,r-l,depth)


def global_normal(z,m,limit,cut=None):
    demand((16*m*m*limit).lo>S,"norm cutoff")
    return positive(z.bracket(m,limit,cut),ZERO,limit)


def separation(z,m,x1,x2,v):
    """Above x1 the normalized second eigenvalue is below the trial level."""
    y = exp(z.b*(v-m*x1))
    tr = series(z.field(1,0,x2),x2)
    gap = 1-y*(tr-1)
    demand(gap.lo>0, "second eigenvalue")
    return lower(gap)


def range_check(z,m,x1,x2,v,sign):
    # D>v iff determinant>0 after checking the second eigenvalue
    demand(sign in (-1,1),"side")
    gap = separation(z,m,x1,x2,v)
    co = z.level(m,x2,v)
    # Use lower endpoint of each signed coefficient. Even when coefficients
    # are intervals for an x-dependent remainder, x stays nonnegative.
    vals = [lower(sign*q) for q in co]
    leaves = positive(vals,x1,x2)
    return dict(leaves=leaves,separation=fmt(gap.lo))


def local_values(z,m,x,n=8):
    # Real x and fixed price. Only used for bracketing proposals and point
    # enclosures, not for a global decision across an interval of x.
    rows = [z.field(i,0,x) for i in range(n+1)]
    E = [series(row,x) for row in rows]
    dyn = E[1]-z.e[1][0][0]
    def evaluate(v):
        w = exp(z.b*(v-m*x))
        values = [a*power(w,i) for i,a in enumerate(E)]
        demand(values[1].hi<(n+1)*S,"alternation")
        err = upper(values[-1]*w*dyn/(n-1))
        val = sum(a*(-1)**i for i,a in enumerate(values))-I(0,err.hi)
        p = sum(i*a*(-1)**(i+1) for i,a in enumerate(values))
        return val,p
    return evaluate


def value(z,m,x,n=8):
    """Interval for the pressure level D at one x. Newton is a proposer."""
    demand(x.lo==x.hi and x.lo>0 and n%2==0,"point level")
    ev = local_values(z,m,x,n)
    v = ZERO
    for _ in range(6):
        f,p = ev(v)
        demand(p.lo>0, "Perron root")
        new = mid(v+mid(f)/(z.b*mid(p)))
        if abs(new.lo-v.lo)<=10**15: break
        v = new
    f,p = ev(v)
    rad = max((f.hi-f.lo)*S//(z.b*p).lo,1000)
    for _ in range(16):
        left,right = v-I(rad),v+I(rad)
        if ev(left)[0].lo>0 and ev(right)[0].hi<0:
            separation(z,m,x,x,right)
            return I(left.lo,right.hi)
        rad *= 2
    raise ArithmeticError("increase trial widths")


def approximate_station(z,m,lo,hi,maximum):
    """Find a trial location. All signs are checked separately."""
    sign = 1 if maximum else -1
    aa,bb = lower(lo),upper(hi)
    for _ in range(24):
        x = mid(I(aa.lo,bb.hi))
        v = mid(value(z,m,x))
        w = exp(z.b*(v-m*x))
        u = ZERO
        for i,terms in enumerate(z.e):
            f = terms[0]
            slope = series(diff(f),x)-i*z.b*m*series(f,x)
            u += power(w,i)*slope*(-1)**i
        if (sign*u).lo>0: aa=x
        else: bb=x
    return mid(I(aa.lo,bb.hi))


def extremum(z,m,bracket,maximum,epsilon):
    x1,x2 = bracket
    x = approximate_station(z,m,x1,x2,maximum)
    demand(x1.hi<x.lo<x2.lo,"location")
    a,c,b = (value(z,m,v) for v in (x1,x,x2))
    if maximum:
        demand(max(a.hi,b.hi)<c.lo,"interior maximum")
        band = I(c.lo,c.hi+epsilon.hi)
        proof = range_check(z,m,x1,x2,upper(band),-1)
    else:
        demand(min(a.lo,b.lo)>c.hi,"interior minimum")
        band = I(c.lo-epsilon.hi,c.hi)
        proof = range_check(z,m,x1,x2,lower(band),1)
    return dict(x=[fmt(x1.lo),fmt(x2.hi)],trial=fmt(x.lo),D=band.pair(),
                levels=[v.pair() for v in (a,c,b)],**proof)
