"""Continuous cold envelope and zero-temperature readouts from 4/7/8-site rings."""
import argparse
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, lcm
import os
if __name__=="__main__":
    for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[name]="1"
import numpy as np
from ft_tc_return_ice import (CODE, no_root, determinant, ground_above, raw, count, basis, certify,
     demand, interval, exponential, S, fmt, provenance, write, contiguous)

NAMES = (*CODE,"descent_cold","threshold_strip_cold")
A,B = F(".37"),F(".38")
COUNT = 400
STOP = F(".13")
BASELINE = F(".21")
BETA = F(11)
PAD = F(".000002")
LOSS = F(".000007")
LANES = ((1,4,F("1.025")),(5,11,F("1.37")))
FAR = ((".13",".2",".000009",".98"),(".2","1.5",".0001",".88"))


def uniform():
    checks = []
    for i,n,e in LANES:
        checks.append(certify(4,0,STOP,e,-4*BASELINE,i,delta=A))
    end = STOP
    for l,h,c,e in FAR:
        l,h,c,e = map(F,(l,h,c,e))
        if l==STOP:
            checks.append(certify(4,l,h,F("1.34"),-4*BASELINE,5,delta=A))
            remainder = 4*exponential(-BETA*e)+11*exponential(-BETA*F("1.34"))
        else:
            remainder = 15*exponential(-BETA*e)
        demand(l==end and (interval(BETA*c)/(1+interval(BETA*c))-
                            remainder).lo>0,"far thermal")
        checks.append(certify(4,l,h,e,-4*BASELINE,1,delta=A))
        end = h
    demand(16*BASELINE**2*end>1,"far slope")
    b = BETA*10/11
    heat = sum(n*exponential(-b*e) for i,n,e in LANES)/interval(4*b)
    limit = 10*(interval((PAD+LOSS)*STOP)+heat)
    thermal = exponential(-BETA*(A+F(".8")))/(interval(BETA)*(1-exponential(-BETA*A)))
    demand(thermal.hi<interval(LOSS*F(".044")).lo,"normal pressure")
    return dict(checks=checks,heat=heat.pair(),normal=thermal.pair(),absQ=fmt(limit.hi))


def trial(d,h):
    # Irrational eigenvectors propose an integer Rayleigh quotient only.
    _,vec = np.linalg.eigh(raw(8,d,h))
    v = [round(t*10**15) for t in vec[:,0]]
    norm = sum(a*a for a in v)
    demand(norm>0,"ray")
    k,z,links = 0,0,0
    for i,(a,m,_,adj) in enumerate(basis(8,False)):
        k += a*v[i]**2
        z += m*v[i]**2
        links += v[i]*sum(v[j] for j in adj)
    return v,(k-h*links/2)/norm,F(z,norm)


def support(d,h,r,s):
    v = np.linalg.eigvalsh(raw(7,d,h))[0]
    a = F(round(v*1e14)-4,10**14)
    demand(count(7,d,h*h,a,True)==0,"seven-site lower")
    m = F(((a-r-s*d)*10**14//(h*h))-1,10**14)
    demand(m-LOSS>BASELINE,"affine trial")
    return a,m


def centre(d):
    y = F(".4")-d
    return y*(F("2.5715")-F("3.08")*y-F(".6")*y*y)


def ground7(d,l,r,slope):
    m = (l+r)/2
    demand(count(7,d,m,slope*m,True)==0,"ground threshold")
    den = lcm(10,d.denominator,slope.denominator)
    return no_root(len(basis(7,True)),l,r,lambda x:
                   determinant(7,d,x,slope*x,den,True,False))


def cell(a,b):
    t = centre((a+b)/2)
    h = F(isqrt(int(t*10**14)),10**7)
    demand(F(".044")<h*h<STOP,"trial field")
    frame,r,s = trial((a+b)/2,h)
    faces = [support(y,h,r,s) for y in (a,b)]
    m = [u[1] for u in faces]
    for width in (".000255",".000275"):
        w = F(width)
        l,u = t-w,t+w
        try:
            checks = [[ground7(d,0,l,-7*v),ground7(d,u,STOP,-7*v)]
                      for d,v in zip((a,b),m)]
            break
        except ArithmeticError:
            if width==".000275":
                raise
    for d,v in zip((a,b),m):
        demand(v>1/(4*(F(".8")+d)),"nonzero")
    far = [[ground_above(d,0,STOP,F(0),-4*(v+PAD)),
            *[ground_above(d,F(x),F(y),F(c),-4*(v-LOSS)) for x,y,c,e in FAR]]
           for d,v in zip((a,b),m)]
    return dict(delta=[fmt(interval(x).lo) for x in (a,b)],h=str(h),vector=frame,
                E7=[str(x[0]) for x in faces],slope=[str(x) for x in m],checks=checks,
                far=far,x0=[str(l),str(u)],
                P0=[fmt(interval(l*min(m)).lo),fmt(interval(u*(max(m)+PAD)).hi)])


def run():
    info = provenance(NAMES)
    bound = uniform()
    rows = []
    for j in range(COUNT):
        row = cell(*(A+(B-A)*i/COUNT for i in (j,j+1)))
        rows.append(row)
        if j%40==0: print(j,row["P0"],flush=True)
    contiguous(rows,"delta",interval(A).lo,interval(B).hi)
    demand(info==provenance(NAMES),"source drift")
    return dict(**info,passed=True,delta=["0.37","0.38"],beta_min=11,numpy=np.__version__,
                rows=rows,uniform=bound,scope="All T=0 maxima; absolute heat only below T=1/11.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
