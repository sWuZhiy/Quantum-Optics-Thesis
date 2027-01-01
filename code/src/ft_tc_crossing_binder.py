"""Universal finite-size moments at the exact thermal turn/tricritical point.

Compute a real continuation of the full crossover function, not saddle
weights. All comparisons use outward integer endpoints, including moments
when the peaks in the associated density are extremely different in mass.
"""
import argparse
from functools import lru_cache
from math import factorial,isqrt
from pathlib import Path

from ft_tc_crossing_fredholm import (I, S, ONE, ZERO, pt, mid, lower, upper,
                                    power, pm, exp, scaled, fmt, SOURCES, demand)
from ft_tc_upper_join import verified, box
from ft_tc_global_report import write
from ft_tc_scale_field import provenance


CODES = (*SOURCES,"upper_join","crossing_binder")
BASE = 10**900
D = 2600
R = 6
CUT = 2197
INITIAL = 11000
DEPTH = 24


def first(j):
    """Integral 0..infinity of y^(2j) exp(-y^6), at scale BASE."""
    # Split at sqrt(13); 13^3=2197.
    demand(0<=j<=2 and 13**3==CUT and (27**CUT)>BASE*10**CUT,"initial tail")
    demand(CUT**(INITIAL+1)*BASE<factorial(INITIAL+1),"alternating remainder")
    scale = BASE*10**1000
    a=b=0
    for i in range(INITIAL,-1,-1):
        k=6*i+2*j+1
        a,b=scale//k+(-CUT*b)//(i+1),-(-scale//k)-CUT*a//(i+1)
    lo=isqrt(13*BASE*BASE)
    demand(a>0 and b>=a,"Horner")
    return a*lo*13**j//scale-1000,-(-b*(lo+1)*13**j//scale)+1000


def plus(*v):
    return sum(x for x,_ in v),sum(y for _,y in v)


def times(x,h,b=1):
    a,c=x if h>=0 else x[::-1]
    return h*a//b,-(-h*c//b)


def generate(qi):
    """Taylor coefficients in t/R, with q=qi/S held exactly fixed."""
    # Radius 9 in t. Re V >= .1 y^6 - 800, integral <= 100 exp(800).
    demand(D>=2600 and R==6 and
           100*3**801*2**(D+1)*10**54<3**(D+1),"outer Cauchy tail")
    p=[[first(j)] for j in range(3)]+[[],[]]
    for i in range(D):
        def col(j,off=0):
            return p[j][i-off] if i>=off else (0,0)
        for j in range(2):
            p[j+3].append(times(plus(times(col(j),2*j+1),
                        times(col(j+2,1),8*R*qi,S),times(col(j+1,2),-2*R*R)),1,6))
        for j in range(3):
            p[j].append(times(plus(times(col(j+2),2*R*qi,S),
                              times(col(j+1,1),-2*R*R)),1,i+1))
    demand(sum(b-a for row in p[:3] for a,b in row)<BASE//10**45,"propagation loss")
    return p[:3]


def at(row,t):
    demand(t.lo==t.hi and 0<=t.lo<=R*S,"Taylor range")
    num,den=t.lo,R*S
    from math import gcd
    g=gcd(num,den)
    num//=g
    den//=g
    v=w=0
    for a,b in reversed(row):
        v=a+num*v//den
        w=b-((-num*w)//den)
    return I(v*S//BASE,-(-w*S//BASE))


def moments(table,q,t,count):
    """j-th Taylor rows for I0,I1,I2 and the next moments, centred at t."""
    p=[[at(row,t)+pm(pt("1e-38"))] for row in table]+[[],[]]
    for i in range(count+1):
        def c(j,k=0):
            return p[j][i-k] if i>=k else ZERO
        for j in range(2):
            p[j+3].append(((2*j+1)*c(j)+8*q*(t*c(j+2)+c(j+2,1))
                         -2*(t*t*c(j+1)+2*t*c(j+1,1)+c(j+1,2)))/6)
        for j in range(3):
            p[j].append((2*q*c(j+2)-2*(t*c(j+1)+c(j+1,1)))/(i+1))
    return p[:3]

def mul(a,b):
    return [sum(a[j]*b[k-j] for j in range(k+1)) for k in range(min(len(a),len(b)))]


def diff(a):
    return [k*v for k,v in enumerate(a) if k]


def minus(a,b):
    return [u-v for u,v in zip(a,b,strict=True)]


def change(a,b):
    """Numerator of (a/b)' in the Taylor basis."""
    return minus(mul(diff(a),b),mul(a,diff(b)))


class Tile:
    def __init__(self,table,q,t):
        self.t=t
        self.q=q
        a,b,c=moments(table,q,t,DEPTH+1)
        # H=(t I1-q I2)/I0. Sheet is in increasing cold offset t.
        h=[t*v-q*w+u for u,v,w in zip([ZERO,*b[:-1]],b,c,strict=True)]
        z=mul(b,b)
        w=mul(a,c)
        data={"heat":h,"optical_ext":change(b,a),"heat_ext":change(h,a),
              "binder":minus([3*x for x in z],w),"binder_ext":change(z,w)}
        self.vals=a,b,c
        self.series={name:co[:DEPTH+1] for name,co in data.items()}
        self.signed=[]
        self.events=[]

    def value(self,x,name,derivative=False):
        from ft_tc_crossing_fredholm import series
        v=x-self.t
        demand(v.mag()<=S//32,"local interval")
        a=self.series[name]
        # On radius one each unnormalised analytic comparison is <10^16.
        # Use the next term and bound the rest geometrically.
        r=I(v.mag())
        if derivative:
            err=2*(DEPTH+1)*10**16*power(r,DEPTH)
            return series(diff(a),v)+pm(err)
        err=2*10**16*power(r,DEPTH+1)
        return series(a,v)+pm(err)

    def read(self,x):
        from ft_tc_crossing_fredholm import series
        a,b,c=[series(row[:DEPTH+1],x-self.t)+pm(
            2*10**16*power(I((x-self.t).mag()),DEPTH+1)) for row in self.vals]
        demand(a.lo>0 and b.lo>0,"positive moments")
        h=(x*b-self.q*c)/a
        return dict(cold=x.pair(),M1=(b/a).pair(),M2=(c/a).pair(),
                    U=(1-a*c/(3*b*b)).pair(),H=h.pair())

    def isolate(self,x,name,depth=0):
        val=self.value(x,name)
        if val.sign():
            self.signed.append((name,val.sign()))
            return
        slope=self.value(x,name,True)
        a,b=lower(x),upper(x)
        if slope.sign():
            sign=slope.sign()
            sa,sb=self.value(a,name).sign(),self.value(b,name).sign()
            if sa*sb==1:
                self.signed.append((name,sa))
                return
            if sa==-sign and sb==sign:
                for _ in range(48):
                    c=mid(I(a.lo,b.hi))
                    v=self.value(c,name).sign()
                    if not v: break
                    if v==sign: b=c
                    else: a=c
                y=I(a.lo,b.hi)
                demand(y.hi-y.lo<scaled("1e-10"),"event width")
                self.events.append(dict(kind=name,orientation=sign,**self.read(y)))
                return
        demand(depth<20,"isolation "+name)
        c=mid(x)
        self.isolate(I(x.lo,c.hi),name,depth+1)
        self.isolate(I(c.lo,x.hi),name,depth+1)


def large(q):
    """t>=6. v=t*y, w=t^-3; W_j=integral v^(2j) exp(-V(v/t))."""
    limit=ONE/216
    demand(q.lo>(144*limit).hi and (1-q*q).lo>scaled(".23"),"tail region")
    # Range integral on [0,12] and analytic envelope on the rest.
    w=[ZERO]*6
    step=S//200
    for i in range(12*200):
        v=I(i*step,(i+1)*step)
        square=v*v
        a=square*limit
        y=I(-square.hi,(-square*(1-2*q*a+a*a)).hi)
        p=exp(y)/200
        for j in range(len(w)):
            w[j]+=p
            p*=square
    for j in range(len(w)):
        cap=exp(pt("-33.12"))*12**(2*j)/(pt("5.52")-ONE*j/6)
        w[j]+=I(0,cap.hi)
    a,b,c,d,e,f=w
    def check(H):
        demand(H.lo>0,"tail condition "+str(H.pair()))
        return fmt(H.lo)
    eps=I(0,limit.hi)
    # Two integrations by parts avoid the vanishing kurtosis numerator.
    deriv=lambda j:2*q*w[j+2]-2*eps*w[j+3]
    H=(b-q*eps*c)/a
    H1=(deriv(1)-q*c-q*eps*deriv(2)-H*deriv(0))/a
    return dict(positive_heat=check(H),falling_heat=check(H+3*eps*H1),
            falling_optical=check(a*c-b*b-q*eps*(a*d-b*c)),
            negative_binder=check(8*q*(b*d-c*c)-6*eps*(b*e-c*d)),
            intervals=[v.pair() for v in w])


def run(path):
    raw=verified(path)
    q=box(raw["chain"]["index"]).sqrt()
    demand((q-mid(q)).mag()<scaled("1e-46") and (q*q).hi<scaled(".77"),
           "control coefficient")
    tail=large(q)
    table=generate(mid(q).lo)
    samples=[]
    events=[]
    count=0
    for i in range(96):
        a,b=S*i//16,S*(i+1)//16
        cell=Tile(table,q,mid(I(a,b)))
        for name in cell.series:
            cell.isolate(I(a,b),name)
        count+=len(cell.signed)
        events+=cell.events
        if not i%4:
            samples.append(cell.read(I(a)))
    samples.append(cell.read(I(b)))
    events.sort(key=lambda v:box(v["cold"]).lo)
    for v in events:
        print(v["kind"],v["orientation"],[float(v[k][0]) for k in ("cold","M1","H","U")])
    demand([(v["kind"],v["orientation"]) for v in events]==
           [("binder_ext",-1),("heat",1),("optical_ext",-1),("binder",-1),
            ("heat_ext",-1),("binder_ext",1)],"unexpected shape")
    # binder_ext is the derivative sign of (I1^2/(I0 I2)), same as U.
    return dict(**provenance(CODES,[path]),passed=True,events=events,samples=samples,
                q=q.pair(),signed_intervals=count,tail=tail,
                scope="Limit in the thermal scaling layer at fixed critical coupling. "
                      "All stationary and zero events listed on [0,6]. "
                      "The tail excludes further optical/heat extrema or sign changes.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--curves",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    write(args.output,run(args.curves.resolve()))
