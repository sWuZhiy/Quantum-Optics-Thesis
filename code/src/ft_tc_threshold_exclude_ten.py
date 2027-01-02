"""Enclose thermal pressure with moments 1..10 and a signed derivative test."""
from fractions import Fraction as F
import math
import numpy as np
from scipy.linalg import eigvalsh
from ft_tc_threshold_exclude_powers import (read,DC,DEPTH,ORDER,BITS,Q,DEN,BASE,
                                          CODE as POWERS,uncertainty)
from ft_tc_descent_again_probe import (Point,ip,lam0,I,S,ONE,fmt,trace,roots,power,demand,
    exp_coeff,positive,mass_poly,load,write,provenance)
from ft_tc_descent_again_long import column, factor, beta_price
from ft_tc_descent_again_tail import CODE as COLD
from ft_tc_threshold_exclude_ground import CODE as ZERO

CODE=tuple(dict.fromkeys((*POWERS,*COLD,*ZERO,"threshold_exclude_ten")))
N=10
UNIT=10**12


def inputs(folder):
    tables,files=load(BASE)
    for n in (9,10):
        raw,extra=read(folder,n)
        # Rescale the fixed powers to absolute trace intervals once.
        rows=[]
        for j,col in enumerate(raw):
            terms=[]
            for m,v in enumerate(col,2*j):
                mult=S*DEN**m
                e=uncertainty(n,m)
                terms.append((((v-e)*mult)//Q,-(-((v+e)*mult)//Q)))
            rows.append(terms)
        tables.append(rows)
        files.extend(extra)
    return tables,files


def extended(raw,n,b,lam):
    demand(8<=b<=16 and n in (9,10),"extended moments")
    radius=F(31,40)*n*b
    demand(radius>=(F(".7")+DC/2)*n*b and 2*radius<DEPTH+2,"row sum")
    remainder=ip((2<<n)*radius**(DEPTH+1)/math.factorial(DEPTH+1)).hi
    norm=power(lam,n)
    a,f=b.numerator,b.denominator
    scale=F(1)
    vals=[]
    for j,col in enumerate(raw):
        l,h=col[-1]
        for m,(lo,hi) in enumerate(reversed(col[:-1])):
            den=(DEPTH-m)*f
            l=lo+l*a//den
            h=hi-(-h*a//den)
        t=I(l*scale.numerator//scale.denominator-remainder,
            -(-h*scale.numerator//scale.denominator)+remainder)/norm
        demand(t.hi>=0,"negative coefficient")
        vals.append(I(max(t.lo,0),t.hi))
        scale*=b*b/((2*j+1)*(2*j+2))
    derivative=[u*j/n for j,u in enumerate(vals) if j]
    j=ORDER+1
    u=n*b/2
    demand(2*u*u*(j+1)<j*(2*j+1)*(2*j+2),"Dyson tail")
    rest=ip((2<<n)*u**(2*j)/math.factorial(2*j))
    vals[-1]+=I(0,rest.hi)
    derivative[-1]+=I(0,(rest*j/n).hi)
    return vals,derivative


def poly(zeros,r):
    demand(r>=1 and r+2*len(zeros)<=N,"test degree")
    return [0]*max(0,r+2*len(zeros)-8)+mass_poly(zeros,min(r,8-2*len(zeros))) if len(zeros)<4 else four(zeros,r)


def four(zeros,r):
    demand(len(zeros)==4 and 1<=r<=2,"quartet")
    # Multiplying the degree-seven window by the extra square.
    row=mass_poly(zeros[:3],r)
    x=zeros[-1]
    demand(type(x) is int and 0<=x<10**7,"last root")
    for _ in range(2):
        row=[10**7*a-x*b for a,b in zip([0]+row,row+[0])]
    return row


def guess(values):
    p=np.array([v.lo/S for v in values])
    norm=p[-1]**(1/N)
    p/=norm**np.arange(N+1)
    for degree in (4,3,2,1,0):
        ix=np.add.outer(np.arange(degree+1),np.arange(degree+1))+N-1-2*degree
        try:
            eig=eigvalsh(p[ix+1],p[ix])
        except np.linalg.LinAlgError:
            continue
        if np.all(eig>0) and .65<eig[-1]<1.00001 and np.all(eig[:-1]<.9*eig[-1]):
            return eig*norm
    raise ArithmeticError("pressure proposal")


def trial(values,b,x):
    demand(0<x<=1 and 8<=b<=16 and len(values)==N+1,"trial")
    eig=guess(values)
    z=roots(eig,eig[-1])
    q=poly(z,N-1-2*len(z))
    Q1=sum(q)
    demand(len(q)==N and Q1>0,"test normalization")
    def test(m):
        scale=(-ip(m*b*x)).exp()
        v=[a*power(scale,j) for j,a in enumerate(values)]
        return trace(v,q),trace(v,[0]+q)
    m0=F(math.floor(math.log(eig[-1])*UNIT/float(b*x)),UNIT)
    w,y=test(m0)
    demand(w.lo>0 and y.lo>0,"trace lower proposal")
    u=m0+F(math.floor(math.log(y.lo/w.hi)*UNIT/float(b*x)),UNIT)
    for i in (2,10,100,1000,10000,100000,1000000):
        lower=u-F(i,UNIT)
        r,t=test(lower)
        if r.lo>0 and t.lo>r.hi:
            break
    demand(r.lo>0 and t.lo>r.hi,"trial lower")
    # Since q grows at least as t^N for t>=1, Tr(t q(t)) gives an upper bound.
    v=m0+F(max(0,math.ceil(math.log(y.hi/(S*Q1))*UNIT/(N*float(b*x)))),UNIT)
    for i in (2,10,100,1000,10000,100000,1000000):
        upper=v+F(i,UNIT)
        r0,t0=test(upper)
        if t0.hi<Q1*S:
            break
    demand(lower<upper and t0.hi<Q1*S,"trial upper")
    return dict(lo=lower,hi=upper,roots=z,reserve=[fmt((t.lo-r.hi)//Q1),fmt(S-(t0.hi+Q1-1)//Q1)])


class Node(Point):
    def __init__(self,tables,b):
        self.b=b
        self.edge=1
        self.lam=lam0(b)
        pairs=[(column if n<=8 else extended)(row,n,b,self.lam) for n,row in enumerate(tables,1)]
        self.lines,self.weighted=zip(*pairs,strict=True)

    def at(self,x):
        return trial(self.moments(x),self.b,x)


def envelopes(nodes,z,delta,eps,n):
    u,v,w=nodes
    shift=ip(N*max(z))
    demand(shift.lo==shift.hi,"exact shift")
    amp=(n*ip(v.b*eps)).exp()
    growth=delta.exp()
    order=len(u.weighted[n-1])
    r=order+1
    demand(growth.hi*100<=101*S and
           2*101*(n*8)**2*(r+1)<100*r*(2*r+1)*(2*r+2),"tilted Dyson tail")
    chord=(u.lam*v.lam).sqrt()
    upper=[]
    lower=[]
    for j,(pt,c) in enumerate(zip(nodes,(*z,sum(z)/2),strict=True)):
        expo=shift-n*ip(c)
        demand(expo.lo>=0,"common exponent")
        row=pt.weighted[n-1]
        val=ONE
        scaled=[]
        for k,coef in enumerate(row,1):
            val*=growth
            if j==2:
                scaled.append(coef/val)
            else:
                scaled.append(coef*val*(growth if k==order else ONE))
        if j==2:
            corr=power(w.lam/chord,n)
            lower.append(factor(expo,[t*corr for t in scaled])[0])
        else:
            upper.append(factor(expo,[t*amp for t in scaled])[1])
            lower.append(factor(expo,row)[1])
    return upper,lower


def mixed(tables,zeros,z):
    q=poly(zeros,N-2*len(zeros))
    norm=sum(q)
    ex=[t.lo for t in exp_coeff(ip(N*max(z)))]+[0]*(ORDER-1)
    out=[]
    for i,c in enumerate((*z,sum(z)/2)):
        p=[u*ip(c).lo//S*norm for u in ex]
        for n,k in enumerate(q):
            if not k:
                continue
            upper,lower=tables[n]
            if k>0:
                line=upper[i] if i<2 else [-(-(r+s)//2) for r,s in zip(*upper,strict=True)]
            else:
                line=[2*x-y for x,y in zip(lower[2],lower[1-i],strict=True)] if i<2 else lower[2]
            demand(len(line)<=len(p),"convolution degree")
            for j,v in enumerate(line):
                p[j]-=k*v
        out.append([v//norm for v in p])
    return out


def slab(u,v,w,s,eps,reference):
    x,z,cc,gaps,solves=beta_price(u,v,w,s,eps,reference)
    a,b,m=u.b,v.b,w.b
    delta=ip((b-a)**2/(4*a*a))
    tables={}
    for roots0 in ([],[3070000],[1950000,3300000],[2800000]):
        for n in range(N,N-2*len(roots0)-1,-1):
            if n not in tables:
                tables[n]=envelopes((u,v,w),z,delta,eps,n)
        vals=[positive(p,x) for p in mixed(tables,roots0,z)]
        if min(k for k,j in vals)>0:
            return dict(beta=[str(a),str(b)],s=str(s),X=str(x),z=list(map(str,z)),cc=str(cc),
                        secants=gaps,roots=roots0,reserves=[fmt(k) for k,j in vals],
                        pieces=[j for k,j in vals],
                        trials=[{**r,"lo":str(r["lo"]),"hi":str(r["hi"])} for r in solves])
    raise ArithmeticError(("stationary exclusion",float(m),float(x),
                           min(k for k,j in vals)/S))
