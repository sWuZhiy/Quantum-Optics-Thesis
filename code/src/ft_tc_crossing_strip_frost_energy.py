"""Four-site global upper price from Delta=.4 to .40026, T<=.06."""
from fractions import Fraction as F
from math import factorial

from ft_tc_crossing_strip_cold import (basis, determinant, count, ground_above, BETA, STOP,
                                       SECTIONS, exponential, interval, demand, certify)
from ft_tc_enclosure import I, ONE, fmt

D0,D1 = F(".4"),F(".40026")
A = 2*D0
C = F(".008")
X = F(".0005")
FLOOR,CEILING = F(".2082"),F(".21")
PRICE,RATE = F(".78"),F("1.1985")


def point_cost(d,x):
    a = d+A
    f = (d-D0)/(16*a**3*(d+D0))
    return -x/a+4*f*x*x+4*C*x**3


def inverse(v):
    """Interpolate integers at j=0,...,n, with one extra check point."""
    n = len(v)-2
    y,f = [0]*(n+1),[1]
    for j in range(n+1):
        p,r = divmod(v[0],factorial(j))
        demand(r==0,"integer coefficients")
        for i,c in enumerate(f):
            y[i] += p*c
        v = [b-a for a,b in zip(v,v[1:])]
        f = [a-j*b for a,b in zip([0]+f,f+[0])]
    demand(v==[0],"degree")
    return y


def cubic():
    m = len(basis(4,True))
    demand(m==6,"translation sector")
    rows = []
    for i in range(5*m+2):
        d = D0+i
        q = 312500*(d+A)**3*(d+D0)
        demand(q.denominator==1,"polynomial scale")
        v = [determinant(4,d,F(j),point_cost(d,F(j)),int(q),True,False)
             for j in range(3*m+2)]
        rows.append(inverse(v))
    p = [inverse(list(column)) for column in zip(*rows)]
    demand(all(not any(v) for v in p[:3]),"zero order")
    # det (Q*(H-E))/x^3 is positive on the whole rectangle.
    rem = sum(abs(v)*STOP**i*(D1-D0)**j for i,row in enumerate(p[3:])
              for j,v in enumerate(row) if i or j)
    demand(p[3][0]>rem,"cubic sign")
    d,x = (D0+D1)/2,STOP/2
    demand(not count(4,d,x,point_cost(d,x),True),"root ordering")
    return dict(degrees=[5*m,3*m],order=3,constant=str(p[3][0]),remainder=str(rem),
                guaranteed=str(C),stop=str(STOP))


def global_tasks():
    g = cubic()
    # Four low excitations at absolute zero-field energy A+d, lower bands >=4*D0.
    rates = [(1,1,F("1.3")),(2,2,F(".45")),(4,1,F(0))]
    shift = F(".002")
    demand(D1-D0<=shift and 4/(A-D1)<11,"energy-rate bounds")
    low = []
    for i,n,q in rates:
        demand(A+D0-(q+shift+4*CEILING)*STOP>1,"elimination floor")
        low.append(certify(4,0,STOP,A+D0,-q-4*FLOOR,i,delta=D0))
    loss = [(n,A+D0,q+shift) for _,n,q in rates]+[(11,4*D0,F(11))]

    def test(cost,start,span,decrease):
        demand(all(v-(r+cost)*span>decrease for _,v,r in loss),"thermal rates")
        z = sum(n*interval(r)*exponential(-start*(v-(r+cost)*span-decrease))
                for n,v,r in loss)
        z += interval(4*CEILING)*exponential(-start*(4*D0-cost*span-decrease))
        return z
    # c(beta)=4*PRICE*exp(-RATE*beta) on (0,X].
    cap = F(7,10**9)
    demand((4*interval(PRICE)*exponential(-RATE*BETA)).hi<interval(cap).lo,"thermal price")
    short = test(cap,BETA,X,RATE)
    long = test(cap,BETA,STOP,F(0))
    demand(short.hi<interval(4*PRICE).lo and long.hi<interval(cap).lo,"uniform budget")
    demand(4*C*X*X>=cap,"upper piece")
    demand(FLOOR<1/(4*(A+D1))-F(".000012")*STOP-C*STOP**2 and
           1/(4*(A+D0))+cap/4<CEILING,"price range")
    # Large x: linear tangent to the convex alpha_0 at the midpoint.
    ac = A+(D0+D1)/2
    tangent = [(2*ac-(A+d))/(4*ac*ac) for d in (D0,D1)]
    demand(FLOOR<min(tangent)<=max(tangent)<CEILING,"tangent price")
    last = STOP
    far = []
    for l,r,c,e in SECTIONS:
        demand(l==last and 0<c<e,"large fields")
        cert = certify(4,l,r,e,-4*FLOOR,1,delta=D0)
        walls = [ground_above(d,l,r,c,-4*p) for d,p in zip((D0,D1),tangent)]
        t = interval(BETA*c)
        sign = t/(1+t)-15*exponential(-BETA*e)
        demand(sign.lo>0,"thermal tail")
        far.append(dict(x=[str(l),str(r)],walls=walls,excited=cert,budget=sign.pair()))
        last = r
    demand(16*FLOOR*FLOOR*last>1,"field tail")
    return dict(cubic=g,excitation=low,cost_cap=str(cap),cost_scaled=short.pair(),
                cost_fixed=long.pair(),near_x=str(X),tail=far)
