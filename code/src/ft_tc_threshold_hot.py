"""Four-nonnegative-power test for the high-T, all-field continuous onset.
All sign evaluations use integer arithmetic including the affine remainders.
"""
import argparse
from math import factorial, comb, isqrt
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
from ft_tc_enclosure import I,S,fmt,scaled
from ft_tc_global_report import write
from ft_tc_scale_field import provenance
from ft_tc_open_trace import demand

CODE=("threshold_hot","global_report","scale_field","enclosure","open_trace")
ONE=10**32
ORDER=56
STOP=18
MAX=Q(9,8)
BITS=330


def up(x,y=ONE):
    return -(-x//y)


def ceil(x):
    return up(x.numerator,x.denominator)


class Aff:
    """v + x*a + y*b + [-e,e], |a|,|b|<=1. Coefficients in units 1/ONE."""
    __slots__=("v","x","y","e")
    def __init__(self,v,x=0,y=0,e=0):
        self.v,self.x,self.y,self.e=v,x,y,e

    def rad(self):
        return abs(self.x)+abs(self.y)+self.e

    def low(self):
        return self.v-self.rad()

    def high(self):
        return self.v+self.rad()

    def __neg__(self):
        return Aff(-self.v,-self.x,-self.y,self.e)

    def __add__(self,b):
        if isinstance(b,int):
            return Aff(self.v+b*ONE,self.x,self.y,self.e)
        return Aff(self.v+b.v,self.x+b.x,self.y+b.y,self.e+b.e)

    __radd__=__add__

    def __sub__(self,b):
        return self+(-b)

    def __rsub__(self,b):
        return -self+b

    def __mul__(self,b):
        if isinstance(b,int):
            return Aff(b*self.v,b*self.x,b*self.y,abs(b)*self.e)
        e=up(abs(self.v)*b.e+abs(b.v)*self.e+self.rad()*b.rad())+3
        return Aff(self.v*b.v//ONE,(self.x*b.v+self.v*b.x)//ONE,
                   (self.y*b.v+self.v*b.y)//ONE,e)

    __rmul__=__mul__

    def div(self,n):
        demand(n>0,"positive divisor")
        return Aff(self.v//n,self.x//n,self.y//n,up(self.e,n)+3)

    def inv(self):
        r=self.rad()
        demand(self.v>r,"reciprocal")
        f=ONE**2
        k=self.v**2
        err=up(f*(self.e*(self.v-r)+r*r),k*(self.v-r))+3
        return Aff(f//self.v,-f*self.x//k,-f*self.y//k,err)

    def sqrt(self):
        m=isqrt(self.low()*ONE)
        k=isqrt(self.v*ONE)
        demand(m>0,"square root")
        r=self.rad()
        err=up(self.e*ONE,2*k)+up(r*ONE,2*k*k)+up(r*r*ONE**2,8*m**3)+3
        return Aff(k,self.x*ONE//(2*k),self.y*ONE//(2*k),err)


def nonnegative_exp(q):
    raw=I(scaled(q)).exp()
    return raw.lo*ONE//S,up(raw.hi*ONE,S)


@lru_cache(None)
def variable(j,sx,axis):
    radius=MAX/sx
    l,h=nonnegative_exp(j*radius)
    d=l*radius.numerator//radius.denominator
    rem=ceil(h*radius**2/(2*(1-radius)))+2*(h-l)+2
    return Aff(l,d if axis==0 else 0,d if axis else 0,rem)


@lru_cache(None)
def series(n):
    # Bivariate nonnegative polynomial in v,u. The number of u-insertions is packed.
    size=1<<n
    demand((size*(3*n)**(ORDER+2*(STOP-1))) < 1<<BITS,"no carries")
    diag=[(n-(i^((2*i)%size+i//(size//2))).bit_count())+(i.bit_count()<<BITS)
          for i in range(size)]
    links=[[i^(1<<j) for j in range(n)] for i in range(size)]
    q=[[0]*(ORDER+1) for _ in range(STOP)]
    for initial in range(size):
        prev=[[0]*size for _ in range(ORDER+1)]
        for flips in range(2*STOP-1):
            a=[0]*size
            if flips==0:
                a[initial]=1
            for p in range(ORDER+1):
                if flips:
                    z=prev[p]
                    a=[v+sum(z[t] for t in links[i]) for i,v in enumerate(a)]
                prev[p]=a
                if flips%2==0:
                    q[flips//2][p]+=a[initial]
                a=[v*r for v,r in zip(a,diag,strict=True)]
    out=[]
    for k,line in enumerate(q):
        # row j stores the polynomial in v/MAX at a fixed u-degree j
        a=[[] for _ in line]
        for p,w in enumerate(line):
            num=factorial(k)*ONE*MAX.numerator**p
            den=factorial(p+2*k)*MAX.denominator**p
            for j in range(p+1):
                a[j].append(((w>>(BITS*j))% (1<<BITS))*num//den)
            demand(w>>(BITS*(p+1))==0,"degree")
        out.append(a)
    return out


def tails(n,k):
    # Function tail and linear terms on the entire square, scaled by ONE.
    z=2*n*MAX
    p=ORDER+1
    demand(z*2<p,"positive Taylor tail")
    bound=Q(2**n*factorial(k)*n**(2*k),factorial(2*k))*z**p/factorial(p)
    return ceil((2+4*p)*ONE*bound)


def horner(row,j,bits):
    v,w=0,0
    for i in range(len(row)-1,-1,-1):
        v=((v*j)>>bits)+row[i]
        w=((w*j)>>bits)+row[i]*i
    return v,w


@lru_cache(512)
def stripe(n,i,bits):
    return [[*zip(*(horner(row,i,bits) for row in a))] for a in series(n)]


def values(n,i,j,bits):
    # v=MAX*i/2^bits, u=MAX*j/2^bits. Positive path representation for the remainder.
    z=2*n*MAX/(1<<bits)
    demand(z<1,"cell size")
    rem=z**2/(2*(1-z))
    out=[]
    for k,(p,q) in enumerate(stripe(n,i,bits)):
        a,b=horner(p,j,bits)
        c,_=horner(q,j,bits)
        rounding=20*(ORDER+2)**3+tails(n,k)
        err=rounding+ceil((a+rounding)*rem)
        out.append(Aff(a,c//i,b//j,err))
    return out


def decision(i,j,bits):
    E=variable(i,1<<bits,0)
    U=variable(j,1<<bits,1)
    disc=E*(U-1)
    L=(E*(1+U)+(disc*disc+4*U).sqrt()).div(2)
    inv=L.inv()
    w=inv*inv
    rho=(E*E-1)*U*w
    a={}
    for n in (2,3,4):
        a[n]=[t*w for t in values(n,i,j,bits)]
        w=w*inv
    c=(a[3][1].div(3)-(rho*a[2][1]).div(2))*(1-rho).inv()
    if 4*c.low()<ONE or 20*rho.high()>11*ONE:
        return None
    base=(4*c).inv()
    y=Aff(ONE)
    for k in range(1,STOP):
        y=y*base
        for n in (2,3,4):
            a[n][k]=a[n][k]*y
    def conv(n,k,s):
        return sum((comb(k,j)*a[n][j]).div(1<<(s*(k-j))) for j in range(k+1))
    bound=(1-rho)*(1-rho)
    checks=[]
    for k in range(2,STOP):
        gap=bound-a[4][k]+rho*(2*conv(3,k,2)-rho*conv(2,k,1))
        if gap.low()<=0:
            return None
        checks.append(gap.low())
    return [c.low(),rho.high(),*checks]


def tail():
    # For k>=STOP, A4(k) is decreasing and A2(k)<=A*(1/4)^k for all k.
    def b(n,k):
        return Q(factorial(k)*n**(2*k),factorial(2*k))
    r=Q(11,20)
    m=max(b(2,j)*4**j for j in range(STOP+1))
    demand(16<2*(2*STOP+1),"tail ratios")
    gap=(1-r)**2-(1+r**4)*b(4,STOP)-r**2*(1+r**2)*m*Q(3,4)**STOP
    demand(gap>0,"tail")
    return dict(envelope=str(m),margin=str(gap))


def run():
    info=provenance(CODE)
    summary=tail()
    rows=[]
    def cover(i,j,bits):
        c=decision(i,j,bits)
        if c is not None:
            rows.append([i,j,bits,*c])
            return
        demand(bits<10,"resolution")
        for a in (-1,1):
            for b in (-1,1):
                cover(2*i+a,2*j+b,bits+1)
    for i in range(1,64,2):
        for j in range(1,64,2):
            cover(i,j,6)
        print(i,len(rows),flush=True)
    demand(sum(1<<(20-2*z[2]) for z in rows)==(1<<18),"area")
    demand(info==provenance(CODE),"source drift")
    return dict(**info,passed=True,order=ORDER,stop=STOP,scale=ONE,tail=summary,
                upper=str(MAX),cells=rows,scope="0<=0.4 beta, beta Delta<=9/8 (both axes). "
                "Closed square, all positive transverse fields.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
