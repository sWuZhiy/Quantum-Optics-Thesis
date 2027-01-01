"""A certified activity enclosure from eight spatial transfer traces.

All x in a given input interval are treated at once. The Perron factor
and the finite-ring remainder are bounded separately. No summation of
nearly cancelling free energies is used at the small-field endpoint.
"""
from math import comb, factorial
from fractions import Fraction

from ft_tc_crossing_fredholm import (
    S, I, ONE, ZERO, pt, mid, upper, power,
    demand, exp, lower, scaled, Fredholm)
from ft_tc_crossing_scaling import FOLDER

TRACES=FOLDER.parent/"moments"/"traces"
LIMIT=pt(".67")


def rat(v):
    return Fraction(mid(v).lo,S)


def poly(z,x):
    """Horner for x >= 0, outward with integer endpoints."""
    a=b=0
    for v in reversed(z):
        a=v.lo+(a*(x.lo if a>=0 else x.hi))//S
        b=v.hi-(-b*(x.hi if b>=0 else x.lo)//S)
    return I(a,b)


def ring_moment(z,i,lim):
    k=z.order+1
    # At fixed flip sequence, the sum of initial Boltzmann weights is
    # at most the zero-field trace by Jensen and spin permutations.
    g=1+power(z.rho,i)
    w=power(z.b/2,2*k)*sum(comb(i,j)*(i-2*j)**(2*k) for j in range(i+1))
    ratio=lim*power(i*z.b/2,2)/((2*k+1)*(2*k+2))
    demand(ratio.hi<S,"tail ratio")
    bound=upper(g*w/((1<<i)*factorial(2*k))/(1-ratio))
    raw=z.z[i-1][0]
    demand(not (raw[0]-g).sign(),"zero-field consistency")
    return [g,*raw[1:],I(0,bound.hi)]


def floor_root(v,p):
    # Integer floor of positive p-th root using Newton.
    x=1<<((v.bit_length()+p-1)//p)
    while x:
        z=((p-1)*x+v//x**(p-1))//p
        if z>=x:
            return x
        x=z
    return 0


def ring_bound(beta,n):
    t=exp(beta*2/5)
    return 1+t*power((t-1)/(t+1),n-1)


def power_root(v,p):
    demand(v.hi>=0,"nonnegative")
    val=v.hi*S**(p-1)
    n=floor_root(val,p)
    demand(n**p<=val<(n+1)**p,"power root")
    return I(n+1)


def det3(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+
            a[2]*(b[0]*c[1]-b[1]*c[0]))


def cubic(mom):
    """Propose a 4 by 4 generalized power-iteration filter. No roots are trusted."""
    base=[mom[i:i+4] for i in range(1,5)]
    cof=[[(-1)**(i+j)*det3(*(row[:j]+row[j+1:] for k,row in enumerate(base) if k!=i))
          for i in range(4)] for j in range(4)]
    m=[[sum(x*mom[2+i+l] for l,x in enumerate(row)) for i in range(4)] for row in cof]
    w=[0,0,0,S]
    for _ in range(32):
        vals=[sum(x*y for x,y in zip(w,row)) for row in m]
        norm=max(map(abs,vals))
        if not norm:return [0,0,0,S]
        w=[x*S//norm for x in vals]
    return w if w[-1]>0 else [-v for v in w]


def ritz(t):
    """Lower by Rayleigh quotient, upper by positivity of the same squared filter."""
    w=cubic([0]+[mid(z).lo for z in t[1:]])
    q=[sum(w[j]*w[i-j] for j in range(4) if i-3<=j<=i) for i in range(7)]
    a=sum(I(y)*z for y,z in zip(q,t[1:8],strict=True))/S
    b=sum(I(y)*z for y,z in zip(q,t[2:],strict=True))/S
    if a.lo<=0 or b.lo<=0:return
    l=lower(b/a)
    d,c,v,u=map(I,w)
    z0=l*(d+l*(c+l*(v+l*u)))
    z1=d+l*(2*c+l*(3*v+4*l*u))
    z2=c+l*(3*v+6*l*u)
    z3=v+4*l*u
    if min(z0.lo,z1.lo,z2.lo,z3.lo,u.lo)<=0:return
    return l,upper(l+(b.sqrt()-z0)/z1)

class Static:
    """At fixed T, Delta, m, enclose the static weight on a finite ring."""
    def __init__(self,T,d,m,limit=LIMIT,folder=TRACES):
        z=Fredholm(folder,rat(d),rat(T),jets=0,domain=(T,d))
        self.T,self.beta,self.m,self.d=T,z.b,m,d
        self.limit=limit
        self.price=z.b*m
        self.raw=[None]+[ring_moment(z,j,limit) for j in range(1,9)]

    def bound(self,x):
        demand(0<=x.lo<=x.hi<=self.limit.hi,"activity domain")
        t=[ZERO]+[poly(row,x) for row in self.raw[1:]]
        l=max((t[i]/t[i-1]).lo for i in range(3,9))
        h=min(power_root(t[i]-self.raw[i][0]+1,i).hi for i in range(5,9))
        if x.hi<scaled(".52"):
            d=ritz(t)
            if d is not None:
                l=max(l,d[0].lo)
                h=min(h,d[1].hi)
        return I(l,h),t

    def ring(self,x,n):
        demand(n>=3,"periodic ring")
        if x.hi==0: return 1+power(self.raw[1][0]-1,n), ZERO, self.raw[1][0]-1
        lam,t=self.bound(x)
        u=exp(self.price*x)/lam-1
        low=lower(lam)
        gap=I(min(power_root(t[j]-power(low,j),j).hi for j in (2,4,8)))
        error=ring_bound(self.beta,n).hi
        if gap.hi<low.lo:
            ratio=power(gap/low,n-2)*(t[2]/(low*low)-1)
            error=min(error,S+ratio.hi)
        return power(1/(1+u),n)*I(S,error),u,gap


def convex_sites(static,n,xscale,d,M):
    """Convexity of log Z_N(h) turns node bounds into whole-bin bounds."""
    a=static.beta*static.m*xscale*n/(d*d)
    sc=exp(a/4)
    weights={j:exp(-a*(j+1)) for j in (2,8,32)}
    seq=[static.ring(power(ONE*j/d,2)*xscale,n)[0] for j in range(M+1)]
    rows=[]
    for i in range(M):
        lo=0
        hi=max(seq[i].hi,seq[i+1].hi)
        for center,sign in [(i,-1),(i+1,1)]:
            y=lower(seq[center])
            if y.lo<=0:continue
            for j,w in weights.items():
                k=abs(center+sign*j)
                if k>M:continue
                u=upper(seq[k])
                fac=ONE if u.hi<=y.lo else 1/power_root(u/y,j)
                lo=max(lo,(y*fac*w).lo)
        rows.append(I(lo,(sc*I(hi)).hi))
    return rows
