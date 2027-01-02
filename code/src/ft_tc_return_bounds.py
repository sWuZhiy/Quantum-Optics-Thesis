"""Majorants for determinant derivatives on the continuous low-field strip."""
from functools import lru_cache
from math import comb, factorial
from fractions import Fraction as F
from ft_tc_return_tables import (B,W,D,U,NB,ND,ORDER,BASE,MODULES,roots,I,S,ONE,ZERO,
    pm,pt,fmt,power,demand,sha,provenance,write,gzip,json,Path,argparse,J)
from ft_tc_crossing_fredholm import zero, elementary, exp, inputs
from ft_tc_return_nodes import at, SOURCE
from ft_tc_upper_bounds import enclose, tail

CODE = (*MODULES, "return_bounds")
X = pt(".06")
V = pt(".001")
TAGS = ((0,0,0),(1,0,0),(2,0,0),(0,1,0),(1,1,0),(0,2,0),
        (0,0,1),(1,0,1),(0,1,1))


def budget():
    notes = []
    for axis,c,h,r in (("beta",B,W,2),("d",D,U,110)):
        half = h*(r*r+1)/(2*r)
        im = h*(r*r-1)/(2*r)
        b,k,d = (c-half,c+half,D-U) if axis=="beta" else (B-W,B+W,c-half)
        q = exp(-b*d)
        a = pt(".8")+d
        w = exp(-b*a/2)
        demand((pt(".02")*(1-q-pt(".02"))-w*w).lo>0,"simple zero-field root")
        z = w/(pt(".98")-q)
        j = (1+exp(-b*a))/a
        alpha = (j+4*z*w/d+2*z*z*q*q/pt(".254"))/(4*pt(".98")*pt(".98")*(1-z*z))
        demand(d.lo>pt(".254").hi and alpha.hi<pt(".36").lo,"thermal response")
        phase = im*(pt(".4") if axis=="beta" else k/2)
        bound = (1+q)*exp(phase+k*X*(alpha+1/(4*d)))/pt(".98")
        total = sum(power(bound,i)*(i**J+1)/factorial(i) for i in range(9))
        demand(total.hi<10**11*S, "analytic coefficient majorant")
        notes.append(dict(axis=axis,alpha=fmt(alpha.hi),major=fmt(total.hi)))
    return notes


@lru_cache(None)
def interpolation(j):
    err = tail(NB,F(2),10**11,j)+2*NB*NB**(2*j)*tail(ND,F(110),10**11)
    return enclose(err/F("5.25")**j)


def strength(b):
    d = pt(".395")
    lam,rho = zero(b,d)
    p = [at(n,b,F(".395"),lam) for n in range(1,9)]
    return [v.hi for v in elementary(p,rho,0,ORDER)[8][0]]


def create(path):
    info = provenance(CODE,inputs(SOURCE,"strong",8))
    notes = budget()
    rows = {str(k):strength(ONE*k/8) for k in range(46,131)}
    write(path,dict(**info,passed=True,rows=rows,ellipses=notes))


def poisson(c,k,x,j):
    demand(k>=j and (c*x).hi<(k-j+1)*S,"Poisson tail")
    return power(c,k)*power(x,k-j)/factorial(k-j)/(1-c*x/(k-j+1))


def product(a,b):
    return [a[0]*b[0],a[0]*b[1]+a[1]*b[0],
            a[2]*b[0]+2*a[1]*b[1]+a[0]*b[2]]


def geometric(a):
    v = 1/(1-a[0])
    demand(v.lo>0,"geometric")
    return [v,v*v*a[1],v*v*(a[2]+2*v*a[1]*a[1])]


def deriv(line,x,j):
    v = ZERO
    for k in range(len(line)-1,j-1,-1):
        v = x*v+line[k]*(factorial(k)//factorial(k-j))
    return v


def error(rows,k,x):
    # beta in [(k-2)/8,(k-1)/8]. Use positivity before normalization.
    b = ONE*k/8
    demand(46<=k<=130 and 0<x.lo==x.hi<=X.hi,"bound domain")
    nrm = exp(pt(".4")/4+pt(".0025")*b)
    g = b/(4*pt(".395"))
    tr = 1+exp(-b*pt(".395"))
    support = [I(v) for v in rows[str(k)]]
    # E8/x and U=p1-p1(0), with their first two x derivatives.
    field = [deriv(support[1:],x,i)+power(tr,8)/factorial(8)*
             poisson(8*g,ORDER,x,i)*8*g/(ORDER+1) for i in range(3)]
    dyn = [tr*(exp(g*x)-1),tr*g*exp(g*x),tr*g*g*exp(g*x)]
    h = nrm*pt("1.525")/8
    high = product(product(field,dyn),geometric([a*h for a in dyn]))
    high = [v*power(nrm,9)/7 for v in high]
    z = b*pt(".22")
    money = z+V
    out = {}
    for i,j,l in TAGS:
        # Differentiation before normalization costs 8 + 0.4*n.
        a = [power(x,j),j*power(x,max(0,j-1)),j*(j-1)*power(x,max(0,j-2))]
        low = product(a,high)
        if l:
            low = product(low,[8+9*(pt(".4")+x),9*ONE,ZERO])
        far = 9**j*sum(comb(i,p)*low[p]*power(9*money,i-p) for p in range(i+1))
        near = cut = ZERO
        for n in range(1,9):
            c = n*(g+z)
            amp = power(tr*nrm,n)/factorial(n)
            # Omitted powers in v; replace (J+1-j+m)! by (J+1-j)! m!.
            a = amp*n**j*power(n*V,J+1-j)
            w = c+n*V
            q = product([power(x,J),J*power(x,J-1),J*(J-1)*power(x,J-2)],
                        [ONE,w,w*w])
            if l:
                q = product(q,[8+n*(pt(".4")+x),n*ONE,ZERO])
            near += a*exp(w*x)*q[i]/factorial(J+1-j)
            # x^(m-1)*tail(c*x,23) and up to two derivatives.
            for m in range(j,J+1):
                order = ORDER+m
                factor = amp*n**m*power(V,m-j)/factorial(m-j)
                if l:
                    factor *= 8+pt(".4")*n+2*(ORDER+1)/z
                lead = power(c,ORDER+1)*power(x,order-i)/factorial(ORDER+1)
                ratio = c*x*(order+1)/(order+1-i)/(ORDER+2)
                if l:
                    ratio *= (ONE*(ORDER+2))/(ORDER+1)
                demand(ratio.hi<S,"high field tail")
                cut += factor*lead*(factorial(order)//factorial(order-i))/(1-ratio)
        out[(i,j,l)] = I((far+near+cut).hi)
    return out


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    create(parser.parse_args().output)
