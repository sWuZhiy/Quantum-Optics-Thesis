"""Outward local calculus for the low-field turning/tricritical intersection.

Inputs are infinite-chain Taylor coefficients, not a fit to temperatures.
All decisions use integer endpoints. No field maximization is assumed unless
a global exclusion and strict concavity audit has established it.
"""
from functools import lru_cache
from math import factorial

from ft_tc_crossing_scaling_chart import (
    B0,D0,RB,RD,RX,MAJOR,DIMS,PAIRS,IND,JET,ORDER,FOLDER,CODES,analytic_disk,pt,power)
from ft_tc_enclosure import I, S, ZERO, ONE, fmt, scaled
from ft_tc_global_report import ROOT
from ft_tc_open_trace import demand
from ft_tc_upper_join import box,verified

FIELD = ROOT/"results"/"runs"/"2027-01-01-ft-tc-scaleup"/"field"
FOLD = FIELD/"fold.json"
CHART = FOLDER/"chart.json"
SOURCES = (*CODES,"crossing_scaling")
B,D,BR,DR,XR,L = map(pt,DIMS)


def pm(i):
    return I(-i.mag(),i.mag())


def symmetric_tail(coef,q,j):
    """Round once, after multiplying by a potentially large Cauchy constant."""
    v=-((-coef.hi*q.hi**j)//S**j)
    return I(-v,v)


def mid(i):
    return I((i.hi+i.lo)//2)


def overlap(a,b):
    return I(max(a.lo,b.lo),min(a.hi,b.hi))


def width(i):
    return i.hi-i.lo


def packed(**items):
    return {key:a.pair() for key,a in items.items()}


def span(a,b):
    return I(min(a.lo,b.lo),max(a.hi,b.hi))


def root(y,f,df,sign,*,limit=22):
    """Strict signs and monotonicity on y first, then interval Newton."""
    demand(sign in (1,-1) and df(y).sign()==sign and f(I(y.lo)).sign()==-sign
           and f(I(y.hi)).sign()==sign,"cannot isolate monotone zero")
    for _ in range(limit):
        center=mid(y)
        prev=width(y)
        y=overlap(y,center-f(center)/df(y))
        if width(y)*100 >= 98*prev:
            break
    demand(not f(y).sign(),"excluded enclosed zero")
    return y


def deriv(n,k):
    return factorial(n)//factorial(n-k)


def table_for(co,p,q):
    return [[((v.lo*c),(v.hi*c)) for i,j in PAIRS if i+j<=JET-p-q
             for v,c in [(row[IND[i+p,j+q]],deriv(i+p,p)*deriv(j+q,q))]]
            for row in co]


def dot(row,arg):
    # Rounded once, after forming the integer product sum.
    lo=hi=0
    for (a,b),(c,d) in zip(row,arg,strict=True):
        if a>=0 and c>=0:
            lo+=a*c
            hi+=b*d
        elif a<=0<=b or c<=0<=d:
            ends=(a*c,b*c,a*d,b*d)
            lo+=min(ends)
            hi+=max(ends)
        elif a<0 and c<0:
            lo+=b*d
            hi+=a*c
        elif a<0:
            lo+=a*d
            hi+=b*c
        else:
            lo+=b*c
            hi+=a*d
    return I(lo//S,-(-hi//S))


def monomial(x,y):
    u,v=[ONE],[ONE]
    for _ in range(JET):
        u.append(u[-1]*x)
        v.append(v[-1]*y)
    return [(z.lo,z.hi) for i,j in PAIRS for z in [u[i]*v[j]]]


@lru_cache(maxsize=12)
def tail_prefactor(p,q):
    # Total degrees m>=JET+1, at most (m+1)*m^(p+q). Bound via
    # (m+1)^(p+q+1) and at most geometric ratio 1/2 for normalized
    # offsets <=1/4 with p+q<=3.
    demand(p+q<=3 and (JET+3)**(p+q+1)<2*(JET+2)**(p+q+1),"geometric jet tail")
    v=2*(JET+2)**(p+q+1)*L/(power(BR,p)*power(DR,q))
    return [v/power(XR,i+1) for i in range(ORDER)]


@lru_cache(maxsize=16)
def field_prefactor(j,p,q):
    # Recenter the beta and Delta disks, keeping at least half the radii.
    # Tail starts at k=ORDER; successive differentiated monomials have
    # ratio <= 1/4 * (ORDER+1)/(ORDER+1-j) <= 1/2 for j<=2.
    demand(0<=j<=2 and 0<=p+q<=2 and 2*(ORDER+1-j)>=ORDER+1,"field derivative")
    return (2*deriv(ORDER,j)*factorial(p)*factorial(q)*L/
            (power(XR,j+1)*power(BR/2,p)*power(DR/2,q)))


class Chart:
    """Return Section(T,Delta) with certificates on real boxes."""
    def __init__(self,file=CHART):
        raw=verified(file)
        demand(raw["passed"] and tuple(raw["dims"])==DIMS and raw["disk"]==analytic_disk()
               and raw["jet"]==JET and raw["order"]==ORDER and
               raw["pairs"]==[list(t) for t in PAIRS],"series settings")
        co=[[box(z) for z in row] for row in raw["response"]]
        demand(len(co)==ORDER and all(len(row)==len(PAIRS) for row in co),"table size")
        self.tables={(i,j):table_for(co,i,j) for i in range(4) for j in range(4-i)}

    def at(self,t,d):
        return self._at(t.lo,t.hi,d.lo,d.hi)

    @lru_cache(maxsize=1024)
    def _at(self,a,b,c,d):
        return Section(I(a,b),I(c,d),self.tables)


class Section:
    """R(x) and (x,T,Delta) derivatives at fixed exchange and omega."""
    def __init__(self,t,d,tables):
        self.t,self.d,self.beta=t,d,t.inv()
        u,v=self.beta-B,d-D
        self.q=I(max((u/BR).mag(),(v/DR).mag()))
        demand(self.q.hi<=S//4,"outside small parameter box")
        self.arg=monomial(u,v)
        self.tables=tables
        self._jets={}

    def jet(self,p=0,q=0):
        if (p,q) not in self._jets:
            rows=self.tables[p,q]
            args=self.arg[:len(rows[0])]
            self._jets[p,q]=[dot(row,args)+symmetric_tail(a,self.q,JET+1-p-q)
                             for row,a in zip(rows,tail_prefactor(p,q),strict=True)]
        return self._jets[p,q]

    def beta_value(self,x,j=0,p=0,q=0):
        demand(0<=x.lo<=x.hi<=XR.lo//4,"field argument")
        terms=self.jet(p,q)
        if not x.hi:
            return terms[j]*factorial(j)
        value=ZERO
        for i in range(ORDER-1,j-1,-1):
            value=value*x+deriv(i,j)*terms[i]
        return value+symmetric_tail(field_prefactor(j,p,q),I(x.hi)/XR,ORDER-j)

    def val(self,x=ZERO,j=0,t=0,d=0):
        """Partial derivative of R with respect to x^j T^t Delta^d."""
        v=lambda p:self.beta_value(x,j,p,d)
        b=self.beta
        if t==0:
            return v(0)
        if t==1:
            return -b*b*v(1)
        if t==2:
            return power(b,4)*v(2)+2*power(b,3)*v(1)
        if t==3:
            return -(power(b,6)*v(3)+6*power(b,5)*v(2)+6*power(b,4)*v(1))
        raise ValueError(t)

    @property
    def alpha(self):
        return self.jet()[0]

    @property
    def F(self):
        return -self.jet()[1]

    @property
    def C(self):
        return -self.jet()[2]

    def maximum(self,xmax):
        """Enclose the maximum on a certified strictly concave interval."""
        a=I(0,xmax.hi)
        if self.F.lo>=0:
            return Max(self,ZERO)
        grad=lambda x:self.val(x,1)
        hess=lambda x:self.val(x,2)
        demand(hess(a).hi<0 and grad(xmax).hi<0,"missing local concavity")
        # Derivative may straddle zero at x=0 across a parameter box.
        # Restrict to the subset where R_x reaches zero at positive x.
        y=overlap(a,self.F/hess(a))
        for _ in range(15):
            c=mid(y)
            u=overlap(y,c-grad(c)/hess(y))
            if width(u)*100>=98*width(y):
                y=u
                break
            y=u
        demand(not grad(y).sign(),"stationary residual")
        if self.F.hi>=0:
            y=I(0,y.hi)
        return Max(self,y)


class Max:
    """Selected one-sided derivatives. Curvature hull when a box crosses F=0."""
    def __init__(self,section,x):
        self.s,self.x=section,x
        self.t=section.t

    @property
    def value(self):
        # Mean-value forms suppress dependence on a moving maximizer.
        x=self.x
        m=mid(x)
        return self.s.val(m)+self.s.val(x,1)*(x-m)

    @property
    def g(self):
        return 1/(4*self.value.sqrt())

    @property
    def mt(self):
        return self.s.val(self.x,t=1)

    def partial(self,q=0):
        """q=0 gives M_TT, q=1 gives M_TDelta."""
        x=self.x
        val=self.s.val
        fixed=val(x,t=2-q,d=q)
        if self.s.F.lo>=0:
            return fixed
        z=fixed-val(x,1,t=1)*val(x,1,t=1-q,d=q)/val(x,2)
        return z if self.s.F.hi<0 else span(z,fixed)

    @property
    def P(self):
        return self.x*self.value

    @property
    def Q(self):
        return self.s.t*self.x*self.mt
