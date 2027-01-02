"""Warm global comparisons by support planes in physical temperature and d."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import os
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from ft_tc_threshold_exclude_floor import CODE as GROUND,LIMIT
from ft_tc_threshold_exclude_grid import (CODE as GRID,Node,read,verified,demand,D,
                                         write,provenance,ip,S,fmt)
from ft_tc_descent_again_cover import B0,propose

CODE=tuple(dict.fromkeys((*GRID,*GROUND,"descent_again_cover","threshold_exclude_rect")))
END=F("7.75")
LOSS=F(".0003")
UNIT=10**11


class Data:
    def __init__(self,folder):
        self.tables=[]
        self.files=[]
        for i in range(len(D)):
            table,files=read(folder,i)
            self.tables.append(table)
            self.files.extend(files)
        self.files.append(folder/"floor.json")
        old=verified(self.files[-1])
        demand(old["passed"] and list(map(F,old["delta"]))==list(D[::2]) and
               F(old["limit"])==LIMIT,"longitudinal support")
        self.slopes=list(map(F,old["slopes"]))

    @lru_cache(maxsize=84)
    def at(self,index,beta):
        return Node(self.tables[index],index,beta)


def interval(a):
    return a.pair()


def exact(z):
    return {**z,"lo":str(z["lo"]),"hi":str(z["hi"])}


def corners(data,j,a,b):
    # The physical temperature of the center is the mean of the endpoints.
    demand(a<=b and a>=B0 and 0<=j<len(D)//2,"rectangle")
    t=2*a*b/(a+b)
    lower,mid,upper=2*j,2*j+1,2*j+2
    demand(D[lower]+D[upper]==2*D[mid] and 2/t==1/a+1/b,"reflection")
    return ([data.at(i,u) for u in (a,b) for i in (lower,upper)],data.at(mid,t))


def support(points,center,s):
    """Return strict per-corner lower lines for the pressure at fixed x=s."""
    middle=center.at(s)
    prices=[p.at(s) for p in points]
    rows=[]
    for p,k,v in zip(points,reversed(points),reversed(prices),strict=True):
        chord=p.normal+k.normal-2*center.normal
        bound=2*middle["lo"]-v["hi"]-F(chord.hi,S)/s
        lower=F((bound*UNIT)//1-1,UNIT)
        demand(lower>0 and (ip(s*(2*middle["lo"]-v["hi"]-lower))-chord).lo>0,
               "support inequality")
        rows.append((lower,F(max(0,chord.hi),S)))
    return rows,[exact(t) for t in [*prices,middle]]


def check(data,j,a,b):
    points,center=corners(data,j,a,b)
    s=propose(center.b)
    cap=min(data.slopes[j:j+2])*LIMIT**2-LOSS
    vals,trials=support(points,center,s)
    X=F(min((cap-v)/m for m,v in vals)*10**8//1-1,10**8)
    demand(s<X<min(pt.edge for pt in points),"field order")
    rows=[]
    for p,(m,c) in zip(points,vals,strict=True):
        demand(m*X+c<cap,"optical line")
        rows.append(dict(**p.exclude(X,m),chord=str(c)))
    return dict(beta=[str(a),str(b)],s=str(s),X=str(X),cap=str(cap),trials=trials,ends=rows)


def run(folder):
    data=Data(folder)
    info=provenance(CODE,data.files)
    cap=min(data.slopes)*LIMIT**2-LOSS
    gain=cap/3-B0*(8*cap**2/45+(F(".8")+D[-1])**2/12)
    demand(gain>0 and cap>0 and LOSS>0,"hot")
    def visit(j,a,b,depth=0):
        try:
            return [check(data,j,a,b)]
        except ArithmeticError as err:
            if depth>=8:
                raise ArithmeticError((j,a,b,err)) from err
            t=(a+b)/2
            return visit(j,a,t,depth+1)+visit(j,t,b,depth+1)
    panels=[[] for _ in data.slopes[:-1]]
    edges=[B0,F(1),F(2),F(3),F(4),F(5),F("5.5"),F(6),F("6.5"),F(7),F("7.25"),F("7.5"),END]
    for a,b in zip(edges,edges[1:]):
        for j,row in enumerate(panels):
            row.extend(visit(j,a,b))
        print(float(b),list(map(len,panels)),flush=True)
    for panel in panels:
        t=B0
        for row in panel:
            a,b=map(F,row["beta"])
            demand(a==t<b,"temperature seam")
            t=b
        demand(t==END,"cold edge")
    demand(info==provenance(CODE,data.files),"source drift")
    return dict(**info,passed=True,delta=list(map(str,D[::2])),loss=str(LOSS),
                T_min=str(1/END),beta0=str(B0),hot=str(gain),panels=panels,threads=1,
                numpy=np.__version__,scipy=scipy.__version__,
                scope="All P(T) strictly below each longitudinal cell's optical cap.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    dest=ap.parse_args().output
    write(dest,run(dest.resolve().parent))
