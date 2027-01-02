"""Quantitative optical shortfall for T >= 1/9.35, including every heat maximum."""
from fractions import Fraction as F
from functools import lru_cache
import argparse
import math
from pathlib import Path
import os
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

from ft_tc_descent_again_spacing import SOURCES,CUT,Point,load,ip,provenance,verified,write,demand,fmt
from ft_tc_descent_again_cover import REF,EPS,B0,B1,WIDTH,DC
from ft_tc_descent_again_long import LongPoint,slab
from ft_tc_descent_again_probe import lam0
from ft_tc_descent_again_tail import propose

CAP=F(".1155")
LIMIT=F("9.35")
CODE=(*SOURCES,"descent_again_loss")


def tighten(point,r):
    a,b=map(F,r["beta"])
    s,x=map(F,(r["s"],r["X"]))
    m=list(F(v["m"]) for v in r["endpoints"])
    # Lower the pressure line just enough to pay for the larger EPS/X.
    mid=lam0((a+b)/2)
    ratio=lam0(a)*lam0(b)/(mid*mid)
    cut=F((x*(CAP-F(".0001"))*10**7//REF),10**7)
    demand(s<cut<x,"trial field")
    ends=[]
    for t,z in zip((a,b),m,strict=True):
        price=F((z-EPS*(1/cut-1/x))*10**11//1,10**11)
        check=ip(t*(CAP-EPS-price*cut)).exp()-ratio
        demand(price+EPS/cut<=z+EPS/x and check.lo>0,"retained pressure comparison")
        ends.append(dict(**point(t).exclude(cut,price),optical=fmt(check.lo)))
    return dict(beta=r["beta"],X=str(cut),endpoints=ends)


def refine(point,a,b,depth=0):
    m=(a+b)/2
    from ft_tc_descent_again_cover import propose as warm_field
    s=warm_field(m)
    p,r,q=(point(t).at(s) for t in (a,b,m))
    ratio=point(a).lam*point(b).lam/(point(m).lam*point(m).lam)
    cc=F(math.floor(math.log(ratio.hi/10**60)*10**11)+2,10**11)
    demand(ip(cc).exp().lo>ratio.hi,"normal")
    try:
        bounds=[(2*m*q["lo"]-u*z["hi"]-cc/s)/t
                for t,u,z in ((a,b,r),(b,a,p))]
        start=F(min((CAP-EPS-cc/t)/w for t,w in zip((a,b),bounds))*10**8//1,10**8)
        demand(s<start,"ordered fields")
        ends=[]
        for t,c in zip((a,b),bounds):
            price=F((c-EPS/s-EPS/start)*10**11//1-1,10**11)
            demand(price+EPS/s+EPS/start<c and t*(CAP-EPS-price*start)>cc,
                   "new comparison")
            ends.append(point(t).exclude(start,price))
        return [dict(beta=[str(a),str(b)],X=str(start),s=str(s),cc=str(cc),
                      endpoints=ends,trial=[str(p["hi"]),str(r["hi"]),str(q["lo"])])]
    except ArithmeticError:
        if depth>=5:
            raise
        return refine(point,a,m,depth+1)+refine(point,m,b,depth+1)


def run(folder):
    tables,files=load(folder)
    files.extend([folder/"cover.json",folder/"spacing.json"])
    info=provenance(CODE,files)
    old,peak=map(verified,files[-2:])
    demand(old["passed"] and peak["passed"] and F(old["eps"])==EPS and
           F(peak["cold_max"])==CUT and CUT>1/LIMIT and F(old["P0_lower"])==REF>CAP,
           "prior")
    high=CAP/3-B0*(8*CAP**2/45+(F(".8")+DC+WIDTH)**2/12)
    demand(high>0,"high temperature")
    @lru_cache(48)
    def point(t):
        return Point(tables,t)
    @lru_cache(36)
    def cold(t):
        return LongPoint(tables,t)
    warm=[]
    for row in old["rows"]:
        try:
            warm.append(tighten(point,row))
        except ArithmeticError:
            print("refine",row["beta"],flush=True)
            warm.extend(refine(point,*map(F,row["beta"])))
    print("pressure panels",len(warm),flush=True)
    def visit(a,b,depth=0):
        m=(a+b)/2
        try:
            return [slab(cold(a),cold(b),cold(m),propose(m),EPS,CAP)]
        except ArithmeticError as e:
            if depth>=6:
                raise ArithmeticError((a,b,e)) from e
            return visit(a,m,depth+1)+visit(m,b,depth+1)
    low=[]
    left=B1
    while left<LIMIT:
        right=min(LIMIT,left+F(".1"))
        low.extend(visit(left,right))
        left=right
        print(float(left),len(low),flush=True)
    edge=B0
    for row in warm+low:
        a,b=map(F,row["beta"])
        demand(a==edge<b,"temperature seam")
        edge=b
    demand(edge==LIMIT and info==provenance(CODE,files),"source drift")
    return dict(**info,passed=True,delta=old["d"],cap=str(CAP),minimum_loss=str(REF-CAP),
                T_min=str(1/LIMIT),high=str(high),warm=warm,low=low,
                scope="Uniform optical upper bound through the entire heat peak region.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    path=p.parse_args().output
    write(path,run(path.resolve().parent))
