"""Pressure brackets from positive polynomials of the spatial transfer operator.

Only the choice of test polynomials and candidate bounds uses floating point.
Every accepted comparison uses the outward fixed-point intervals or integers.
"""
from fractions import Fraction as F
from math import ceil, factorial, floor, log
import numpy as np
from scipy.linalg import eigvalsh

from ft_tc_descent_again_moments import (DC,CODE,N,ORDER,DEPTH,ONE,I,S,scaled,
                                         demand,load,write,provenance)
from ft_tc_enclosure import fmt
from ft_tc_scale_field import power

MODULES=(*CODE,"descent_again_probe")
STEP=10**10


def ip(q):
    """F to outward interval."""
    a,b=q.numerator*S,q.denominator
    return I(a//b,-(-a//b))


def lam0(beta):
    b,d=ip(beta),ip(DC)
    v=(-b*d).exp()
    return ((b*(ip(F(".2"))+d/2)).exp()*
            (1+v+((1-v)*(1-v)+4*(-b*(d+ip(F(".8")))).exp()).sqrt())/2)


def radius(b):
    return ceil(7/(b*b))


def coeffs(table,n,b,edge,lam):
    """Enclose Tr(K/lam)^n for y=x/edge in [0,1], including the last term."""
    demand(0<b<=8 and 0<b*b*edge<=64,"analytic scope")
    vals=[]
    a,f=b.numerator,b.denominator
    u=b*b*edge
    factor=F(1)
    norm=power(lam,n)
    for k,col in enumerate(table):
        l,h=col[-1]
        for j,(ll,hh) in enumerate(reversed(col[:-1])):
            den=(DEPTH-j)*f
            l=ll+(l*a)//den
            h=hh-(-h*a//den)
        z=I(l*factor.numerator//factor.denominator-1,
            -(-h*factor.numerator//factor.denominator)+1)/norm
        demand(z.hi>=0,"negative weight")
        vals.append(I(max(0,z.lo),z.hi))
        factor*=u/((2*k+1)*(2*k+2))
    # Diagonal dwell weights divided by lam^n are at most 1. The tail of
    # the even exponential is less than twice its first omitted term.
    rem=2*(1<<n)*factor*F(n,2)**(2*len(vals))
    vals[-1]+=I(0,ip(rem).hi)
    return vals


def evaluate(line,y):
    r=I(0)
    for c in reversed(line):
        r=r*y+c
    return r


def mass_poly(zeros,r):
    """Integer coefficients of t^r prod (10^7 t-k)^2 with 0<=k<10^7."""
    demand(r>=1 and r+2*len(zeros)<=N,"polynomial degree")
    row=[0]*r+[1]
    for z in zeros:
        demand(type(z) is int and 0<=z<10**7,"root")
        for _ in range(2):
            row=[10**7*a-z*b for a,b in zip([0]+row,row+[0])]
    return row


def fit(values):
    """Only propose roots. Ill-conditioned mass matrices fall back to fewer roots."""
    p=np.array([(v.lo+v.hi)/(2*S) for v in values])
    norm=p[-1]**(1/N)
    p/=norm**np.arange(N+1)
    for degree in range((N-2)//2,-1,-1):
        ix=np.add.outer(np.arange(degree+1),np.arange(degree+1))+N-1-2*degree
        try:
            z=eigvalsh(p[ix+1],p[ix])
        except np.linalg.LinAlgError:
            continue
        if np.all(z>0) and (.65<z[-1]<1.00001) and np.all(z[:-1]<.85*z[-1]):
            return z*norm
    raise ArithmeticError("no pressure proposal")


def roots(z,scale):
    return [max(0,min(9500000,round(10**7*float(a)/scale))) for a in z[:-1]]


def trace(values,poly):
    return sum((v*c for v,c in zip(values[1:],poly[1:])),I(0))


def compare(values,b,x,m,zeros):
    """Lower comparison is positive for R>m. Upper positive for R<m."""
    scale=(-ip(b*x*m)).exp()
    line=[v*power(scale,j) for j,v in enumerate(values)]
    q=mass_poly(zeros,N-1-2*len(zeros))
    bottom=trace(line,[a-b for a,b in zip([0]+q,q+[0])])
    top=sum(q)-trace(line,[0]+q)
    return (bottom/sum(q)).lo,(top/sum(q)).lo


def trial(values,b,x):
    z=fit(values)
    zeros=roots(z,z[-1])
    a=floor(log(z[-1])*STEP/float(b*x))
    # Quotient Tr(Kq)/Tr(q) at an exactly chosen scale, then bound its log.
    ref=F(a,STEP)
    scale=(-ip(b*x*ref)).exp()
    line=[v*power(scale,j) for j,v in enumerate(values)]
    q=mass_poly(zeros,N-1-2*len(zeros))
    y=trace(line,[0]+q)
    w=trace(line,q)
    demand(w.lo>0 and y.lo>0,"trial weight")
    guess=ref+F(floor(log((y/w).lo/S)*STEP/float(b*x))-1,STEP)
    for k in (1,10,100,1000,10000):
        low=guess-F(k,STEP)
        l=compare(values,b,x,low,zeros)[0]
        if l>0:
            break
    demand(l>0,"trial lower")
    # A crude initial upper bound follows from the monotonicity of q.
    # Narrow it numerically, then verify the final choice independently.
    norm=sum(q)
    yc=(y.lo+y.hi)/(2*S*norm)
    def poly(r):
        v=r**(N-2*len(zeros))
        for u in zeros:
            v*=((10**7*r-u)/(10**7-u))**2
        return v
    lft,rgt=.98,max(1.02,yc+1)
    for _ in range(55):
        mid=(lft+rgt)/2
        if poly(mid)<yc:
            lft=mid
        else:
            rgt=mid
    high0=ref+F(ceil(log(rgt)*STEP/float(b*x)),STEP)
    for k in (1,10,100,1000,10000,100000,1000000):
        high=high0+F(k,STEP)
        u=compare(values,b,x,high,zeros)[1]
        if u>0:
            break
    demand(low<high and u>0,"trial upper")
    return dict(lo=low,hi=high,roots=zeros,reserve=[fmt(l),fmt(u)])


def exp_coeff(z):
    """exp(z*y), 0<=y<=1. A variable last coefficient includes the remainder."""
    demand(0<=z.lo<=z.hi<(ORDER+1)*S,"exp argument")
    out=[ONE]
    for i in range(1,ORDER+1):
        out.append(out[-1]*z/i)
    out[-1]=I(out[-1].lo,(out[-1]/(1-z/(ORDER+1))).hi)
    return out


def convolve(a,b,upper):
    out=[0]*(len(a)+len(b)-1)
    for j,x in enumerate(a):
        for k,y in enumerate(b):
            out[j+k]+=x*y
    if upper:
        return [-(-v//S) for v in out]
    return [v//S for v in out]


def lower_polynomial(lines,zeros,z):
    """Lower polynomial for exp(N*z*y) times q(1)-Tr q(K/lam/exp(z*y))."""
    q=mass_poly(zeros,N-2*len(zeros))
    p=[t.lo for t in exp_coeff(N*z)]+[0]*ORDER
    norm=sum(q)
    p=[a*norm for a in p]
    for k,c in enumerate(q):
        if c==0:
            continue
        a=lines[k-1]
        b=exp_coeff((N-k)*z)
        if c>0:
            vals=convolve([v.hi for v in a],[v.hi for v in b],True)
        else:
            vals=convolve([v.lo for v in a],[v.lo for v in b],False)
        p=[x-c*y for x,y in zip(p,vals,strict=True)]
    return [v//norm for v in p]


def positive(p,start):
    """Horner with a nonnegative coordinate, then bisection if needed."""
    def visit(l,h,k):
        r=p[-1]
        for a in reversed(p[:-1]):
            r=a+r*(l if r>=0 else h)//S
        if r>0 or k==18:
            return r,1
        m=(l+h)//2
        u,a=visit(l,m,k+1)
        if u<=0:
            return u,a
        v,b=visit(m,h,k+1)
        return min(u,v),a+b
    demand(0<start<1,"positive field")
    return visit(ip(start).lo,S,0)


class Point:
    def __init__(self,tables,b):
        self.b=b
        self.lam=lam0(b)
        self.edge=radius(b)
        self.lines=[coeffs(tab,j,b,self.edge,self.lam) for j,tab in enumerate(tables,1)]

    def moments(self,x):
        demand(0<=x<=self.edge,"field")
        y=ip(x/self.edge)
        return [I(0)]+[evaluate(v,y) for v in self.lines]

    def at(self,x):
        return trial(self.moments(x),self.b,x)

    def exclude(self,start,m):
        demand(m>0 and 16*m*m*self.edge>1,"external slope")
        z=fit(self.moments(start))
        zeros=roots(z,ip(start*m*self.b).exp().lo/S)
        poly=lower_polynomial(self.lines,zeros,ip(m*self.b*self.edge))
        bound,count=positive(poly,start/self.edge)
        demand(bound>0,"field comparison")
        return dict(m=str(m),roots=zeros,edge=self.edge,pieces=count,margin=fmt(bound))
