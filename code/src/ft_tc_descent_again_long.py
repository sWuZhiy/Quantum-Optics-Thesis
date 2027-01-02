"""Low-temperature activation: pressure and its flip-count moments.

The x derivative below multiplies each path by its number of flip pairs.
It never differentiates an interval containing a truncated series.
"""
from fractions import Fraction as F
from math import factorial
from ft_tc_descent_again_probe import (I,S,N,ONE,ORDER,DEPTH,DC,MODULES,ip,lam0,
    power,demand,Point,trial,fit,roots,exp_coeff,convolve,mass_poly,positive,fmt)


def column(raw,n,b,lam):
    """Enclose Z_n/lam^n and (Z_n)'/(n lam^n), prime with respect to x."""
    demand(8<=b<=16,"cold moment budget")
    # Cauchy on |h|=1 for each field coefficient of the beta Taylor tail.
    row=F(31,40)*n*b
    demand(row>=(F(".2")+DC/2+F(".5"))*n*b and 2*row<DEPTH+2,"row sum")
    rem=ip((2<<n)*row**(DEPTH+1)/factorial(DEPTH+1)).hi
    norm=power(lam,n)
    a,f=b.numerator,b.denominator
    factor=F(1)
    vals=[]
    for j,v in enumerate(raw):
        l,h=v[-1]
        for k,(low,high) in enumerate(reversed(v[:-1])):
            den=(DEPTH-k)*f
            l=low+l*a//den
            h=high-(-h*a//den)
        t=I(l*factor.numerator//factor.denominator-rem,
           -(-h*factor.numerator//factor.denominator)+rem)/norm
        demand(t.hi>=0,"weight")
        vals.append(I(max(0,t.lo),t.hi))
        factor*=b*b/((2*j+1)*(2*j+2))
    deriv=[v*j/n for j,v in enumerate(vals) if j]
    # The k/(k-1) factor is included in the geometric ratio for the derivative.
    u=F(n,2)*b
    j=ORDER+1
    demand(2*u*u*(j+1)<j*(2*j+1)*(2*j+2),"Dyson tail")
    rest=ip((2<<n)*u**(2*j)/factorial(2*j))
    vals[-1]+=I(0,rest.hi)
    deriv[-1]+=I(0,(rest*j/n).hi)
    return vals,deriv


class LongPoint(Point):
    def __init__(self,tables,b):
        self.b=b
        self.edge=1
        self.lam=lam0(b)
        self.lines,self.weighted=zip(*[column(row,n,b,self.lam)
                                        for n,row in enumerate(tables,1)],strict=True)


def factor(z,alpha):
    """Enclose exp(z*x) times a nonnegative polynomial, 0<=x<=1."""
    p=exp_coeff(z)
    return (convolve([v.lo for v in alpha],[v.lo for v in p],False),
            convolve([v.hi for v in alpha],[v.hi for v in p],True))


def shapes(pts,z,delta,eps,n):
    """Two upper endpoints plus the three data for the secant lower bound."""
    u,v,w=pts
    shift=ip(N*max(z))
    demand(shift.lo==shift.hi,"exact exponent")
    a=(n*ip(v.b*eps)).exp()
    growth=delta.exp()
    # The degree ORDER-1 coefficient of dZ/dx absorbs the Dyson tail.
    # Its leading omitted term carries exponent ORDER+1 and the modified
    # successive-term ratio is still less than 1/2.
    demand(growth.hi*100<=101*S and
           2*101*64**2*(ORDER+2)<100*(ORDER+1)*(2*ORDER+3)*(2*ORDER+4),"dilated tail")
    chord=(u.lam*v.lam).sqrt()
    upper=[]
    lower=[]
    for j,(pt,c) in enumerate(zip(pts,(*z,sum(z)/2),strict=True)):
        expo=shift-n*ip(c)
        demand(expo.lo>=0,"field exponent")
        row=pt.weighted[n-1]
        val=ONE
        scaled=[]
        for k,coef in enumerate(row,1):
            val*=growth
            if j==2:
                # Only its lower endpoint is used, the tail may be dropped.
                scaled.append(coef/val)
            else:
                scaled.append(coef*val*(growth if k==ORDER else ONE))
        if j==2:
            corr=power(w.lam/chord,n)
            lower.append(factor(expo,[t*corr for t in scaled])[0])
        else:
            upper.append(factor(expo,[t*a for t in scaled])[1])
            # In either half of the longitudinal band the tilted moment
            # is at least its central value. Extrapolate the latter.
            lower.append(factor(expo,row)[1])
    return upper,lower


def beta_price(u,v,w,s,eps,reference):
    """Use the log-pressure secants. Extra cc/X leaves an affine proxy."""
    a,b,m=u.b,v.b,w.b
    demand(a<m<b and 2*m==a+b and s>0,"inverse temperatures")
    p,r,q=u.at(s),v.at(s),w.at(s)
    cost=u.lam*v.lam/(w.lam*w.lam)
    # Proposed scalar, independently checked after rounding.
    import math
    scale=10**11
    cc=F(math.floor(math.log(cost.hi/S)*scale)+2,scale)
    demand(cc>0 and ip(cc).exp().lo>cost.hi,"zero chord")
    # Initially choose X near the maximum allowed by the optical test.
    x=F(425,1000)
    for _ in range(3):
        p1,r1=u.at(x),v.at(x)
        x=F(math.floor(min((reference-eps-cc/t)/z["hi"]
              for t,z in ((a,p1),(b,r1)))*10**8)-2,10**8)
    left,right=u.at(x),v.at(x)
    demand(s<x<1,"trial versus cutoff")
    upper=[(2*m*q["lo"]-b*r["hi"]-cc/s)/a,(2*m*q["lo"]-a*p["hi"]-cc/s)/b]
    z=[]
    secants=[]
    for t,other,o,h,cap in ((a,b,r,left,upper[0]),(b,a,p,right,upper[1])):
        price=F(math.floor((cap-eps/s-cc/(t*x))*scale)-2,scale)
        demand(4*price>1,"large fields")
        y=ip((2*m*q["lo"]-other*o["hi"]-t*(price+eps/s+cc/(t*x)))*s).exp()-cost
        ex=ip(t*(reference-eps-h["hi"]*x)).exp()-cost
        demand(min(ex.lo,y.lo)>0,"trial and optical chords")
        z.append(t*price)
        secants.append([fmt(ex.lo),fmt(y.lo)])
    return x,z,cc,secants,[p,r,q,left,right]


def combine(tables,zeros,z):
    """Test both ends and the midpoint of the piecewise linear inequalities."""
    poly=mass_poly(zeros,N-2*len(zeros))
    val=sum(poly)
    prices=[ip(t) for t in (*z,sum(z)/2)]
    c=ip(N*max(z))
    exp=[t.lo for t in exp_coeff(I(c.hi))]+[0]*(ORDER-1)
    test=[]
    for i,price in enumerate(prices):
        p=[v*price.lo//S*val for v in exp]
        for n,k in enumerate(poly):
            if not k:
                continue
            upper,lower=tables[n]
            if k>0:
                line=upper[i] if i<2 else [-(-(r+s)//2) for r,s in zip(*upper,strict=True)]
            else:
                line=[2*x-y for x,y in zip(lower[2],lower[1-i],strict=True)] if i<2 else lower[2]
            p=[u-k*v for u,v in zip(p,line,strict=True)]
        test.append([v//val for v in p])
    return test


def slab(u,v,w,s,eps,reference):
    x,z,cc,gaps,solves=beta_price(u,v,w,s,eps,reference)
    a,b,m=u.b,v.b,w.b
    delta=ip((b-a)**2/(4*a*a))
    lev=fit(w.moments(x))
    estimates=roots(lev,ip(sum(z)*x/2).exp().lo/S)
    tables={}
    margin=0
    for roots0 in ([2700000],estimates[-1:],[3100000],[]):
        for n in range(N,N-2*len(roots0)-1,-1):
            if n not in tables:
                tables[n]=shapes((u,v,w),z,delta,eps,n)
        checks=combine(tables,roots0,z)
        tests=[positive(test,x) for test in checks]
        margin=min(v0 for v0,_ in tests)
        if margin>0:
            break
    demand(margin>0,"derivative comparison "+str((float(m),fmt(margin))))
    return dict(beta=[str(a),str(b)],s=str(s),X=str(x),z=list(map(str,z)),cc=str(cc),
                secants=gaps,roots=roots0,reserves=[fmt(t) for t,_ in tests],
                pieces=[k for _,k in tests],trials=[{**r,"lo":str(r["lo"]),"hi":str(r["hi"])}
                                                    for r in solves])
