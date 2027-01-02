"""Full temperature tails for optical increments near the low-field spectral sign change."""
import argparse
import os
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

from fractions import Fraction as F
from functools import lru_cache
from math import log, floor
from pathlib import Path
import numpy as np
import scipy

from ft_tc_descent_again_zero import BASE, DC, WIDTH
from ft_tc_descent_again_reference import REF,CEILING
from ft_tc_descent_again_probe import MODULES, Point, ip, STEP, demand, fmt, S, load, provenance, write
from ft_tc_upper_join import verified

SOURCES=(*MODULES,"upper_join","descent_again_reference","descent_again_cover")
B0=F(".4")
B1=F(8)
EPS=WIDTH/2


def high():
    """Taylor inequality proving a pointwise exclusion for beta in (0,B0]."""
    A=F(".8")+DC+WIDTH
    gain=REF/3-B0*(8*REF**2/45+A*A/12)
    demand(gain>0 and REF>0 and B0>0,"high temperature")
    return str(gain)


def scalar(data):
    return {**data,"lo":str(data["lo"]),"hi":str(data["hi"])}


def propose(beta):
    # The selected trial field need not be a stationary point.
    abscissa=[.4,1.,2.,3.,4.,4.5,5.,5.5,6.,6.5,7.,7.5,8.]
    points=[.65,.25,.15,.12,.10,.14,.232,.292,.332,.361,.380,.395,.404]
    return F(round(float(np.interp(float(beta),abscissa,points))*10**5),10**5)


def target(u,v,w,s,eps=EPS):
    """Convex secant lower tests for trial and zero field. Return endpoint slopes."""
    a,b,m=u.b,v.b,w.b
    demand(a<m<b and 2*m==a+b and s>0,"inverse temperature order")
    p,r,q=u.at(s),v.at(s),w.at(s)
    cost=(u.lam*v.lam)/(w.lam*w.lam)
    cc=F(floor(log(cost.hi/S)*STEP)+3,STEP)
    demand(ip(cc).exp().lo>cost.hi,"zero secant")
    # First compute a conservative width without the longitudinal cost.
    upper=[(2*m*q["lo"]-b*r["hi"]-cc/s)/a,(2*m*q["lo"]-a*p["hi"]-cc/s)/b]
    demand(min(upper)>0,"coarse slope")
    i=[a,b]
    x0=min((REF-eps-cc/t)/z for t,z in zip(i,upper))
    demand(x0>s and x0>0,"coarse cutoff")
    shift=eps*(1/x0+1/s)
    slopes=[F(floor((z-shift)*STEP)-1,STEP) for z in upper]
    demand(min(slopes)>0,"cutoff slope")
    x=F(floor(min((REF-eps-cc/t)/z for t,z in zip(i,slopes))*10**7)-1,10**7)
    demand(x>=x0,"cutoff proposal")
    test=[]
    for t,z,other,k in ((a,slopes[0],b,r),(b,slopes[1],a,p)):
        lift=z+eps*(1/x+1/s)
        y=ip((2*m*q["lo"]-t*lift-other*k["hi"])*s).exp()-cost
        h=ip(t*(REF-eps-z*x)).exp()-cost
        demand(min(y.lo,h.lo)>0,"thermal secant")
        test.append(dict(support=fmt(y.lo),optical=fmt(h.lo)))
    checks=[t.exclude(x,z) for t,z in zip((u,v),slopes)]
    return dict(beta=list(map(str,(a,b))),s=str(s),X=str(x),trial=list(map(scalar,(p,r,q))),
                endpoints=checks,secants=test)


def run(folder):
    table,files=load(folder)
    files.append(folder/"reference.json")
    params=provenance(SOURCES,files)
    z=verified(files[-1])
    demand(z["passed"] and list(map(F,z["reference"]))==[REF,CEILING] and
           list(map(F,z["d"]))==[DC-WIDTH,DC+WIDTH],"baseline")
    hot=high()
    @lru_cache(48)
    def point(b):
        return Point(table,b)
    def visit(l,r,depth=0):
        m=(l+r)/2
        try:
            data=target(point(l),point(r),point(m),propose(m))
            print("pass",float(l),float(r),flush=True)
            return [data]
        except ArithmeticError as e:
            if depth>=10:
                raise ArithmeticError((l,r,e)) from e
            return visit(l,m,depth+1)+visit(m,r,depth+1)
    edges=[B0,F(1),F(2),F(3),F(4),F(5),F(6),F(7),B1]
    out=[v for l,r in zip(edges,edges[1:]) for v in visit(l,r)]
    left=B0
    for item in out:
        a,b=map(F,item["beta"])
        demand(a==left and b>a,"coverage")
        left=b
    demand(left==B1 and params==provenance(SOURCES,files),"source or temperature drift")
    return dict(**params,passed=True,d=[str(DC-WIDTH),str(DC+WIDTH)],eps=str(EPS),
                P0_lower=str(REF),hot_until=str(B0),hot_margin=hot,max_beta=str(B1),
                T_min=str(1/B1),rows=out,numpy=np.__version__,scipy=scipy.__version__,threads=1,
                scope="P<P0 for all global maximizers on the stated infinite-chain temperature tail.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    path=parser.parse_args().output
    write(path,run(path.resolve().parent))
