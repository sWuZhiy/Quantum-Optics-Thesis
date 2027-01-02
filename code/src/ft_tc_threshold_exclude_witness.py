"""A latent heat witness and longitudinally uniform field cutoffs."""
import argparse
from fractions import Fraction as F
import os
from pathlib import Path
if __name__=="__main__":
    for k in ("MKL_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[k]="1"

import numpy as np
import scipy
from ft_tc_threshold_exclude_heat import (CODE as COLD,D,TARGET,END,Data,normal_bound,ip,
    I,S,power,fit,positive,provenance,write,positive_line,exact,exp_coeff,demand,fmt,
    lower_polynomial,roots,support,corners)
from ft_tc_descent_again_probe import convolve,ONE
from ft_tc_upper_join import verified

CODE=(*COLD,"threshold_exclude_witness")
B=F("5.9")
A=F("5.975")
CASE=F(".325")
SMALL=F(".16")
CUT=F(".307")
BINS=64


def near(p,price):
    """Use a test with exactly zero constant to handle the open end."""
    demand(p.b==B and p.edge==1 and 0<p.rho.lo<=p.rho.hi<S,"normal root")
    z=ip(B*price)
    r=p.rho
    coefs=(r*r,-2*r,ONE)
    y=[v*(1-r)*(1-r) for v in exp_coeff(8*z)]
    lhs=y+[I(0)]*(len(y)-1)
    for n,c in zip((6,7,8),coefs,strict=True):
        row=p.lines[n-1]
        exp=exp_coeff((8-n)*z)
        l=convolve([t.lo for t in row],[t.lo for t in exp],False)
        h=convolve([t.hi for t in row],[t.hi for t in exp],True)
        lhs=[s-c*I(a,b) for s,a,b in zip(lhs,l,h,strict=True)]
    demand(lhs[0].lo<=0<=lhs[0].hi,"true constant")
    return positive_line([t.lo for t in lhs[1:]],SMALL)


def inside(p,cost):
    demand(p.edge==1 and 0<SMALL<CUT<1,"field range")
    # D<cost*x on the selected closed interval.
    q=fit(p.moments(CUT))
    z=ip(p.b*cost)
    zeros=roots(q,ip(p.b*cost*CUT).exp().lo/S)
    line=lower_polynomial(p.lines,zeros,z)
    y=[int((v*CUT**j)//1) for j,v in enumerate(line)]
    low,count=positive(y,SMALL/CUT)
    demand(low>0,"interior exclusion")
    return dict(m=str(cost),roots=zeros,pieces=count,margin=fmt(low))


def normal_loss(a,b):
    """Lower normal term before adding the positive slope increment."""
    lows=[]
    for j in range(BINS):
        l=a+(b-a)*j/BINS
        h=l+(b-a)/BINS
        w,heat=normal_bound(B,l,h)
        before=normal_bound(A,l,h)[0]
        lows.append(((w-before)*ip(A/(A-B))-heat).lo)
    return F(min(lows),S)


def compare(data,j):
    pts,c=corners(data,j,B,B)
    vals,trials=support(pts,c,CASE)
    vals=vals[:2]
    small=near(pts[0],min(a for a,b in vals))
    # Here x<s, hence the common normal-pressure chord divided by x
    # would be larger than at the trial. Pay its full cost at SMALL.
    fields=[dict(**inside(pt,m-c0/SMALL),support=str(m),chord=str(c0))
            for pt,(m,c0) in zip(pts,vals)]
    previous,q=corners(data,j,A,A)
    before=previous[:2]
    defect=F(max(0,(before[0].normal+before[1].normal-2*q.normal).hi),S)
    checked=[]
    margins=[]
    for point,(m,_) in zip(before,vals,strict=True):
        trial=point.at(F(".331"))
        for step in (3,6,12,25,50,100,200):
            r=trial["hi"]+F(step,10**7)
            try:
                check=point.exclude(CUT,r)
                break
            except ArithmeticError:
                if step==200:
                    raise
        checked.append(dict(**check,trial=exact(trial)))
        margins.append(m-r)
    norm=normal_loss(pts[0].d,pts[1].d)
    demand(min(margins)>0,"slope order")
    lower=norm+A/(A-B)*(min(margins)*CUT-defect)
    demand(lower>TARGET,"heat witness "+str((j,float(lower),float(defect))))
    print(j,float(lower),flush=True)
    return dict(delta=list(map(str,(pts[0].d,pts[1].d))),trials=trials,near=small,
                interior=fields,before=checked,defect=str(defect),normal=str(norm),Q=str(lower))


def run(folder):
    data=Data(folder)
    data.files.extend([folder/"heat.json",folder/"rect.json"])
    info=provenance(CODE,data.files)
    cold,hot=map(verified,data.files[-2:])
    demand(cold["passed"] and hot["passed"] and
           cold["delta"]==hot["delta"]==list(map(str,D[::2])) and
           F(cold["T_max"])==F(hot["T_min"])==1/END and
           F(cold["upper"])==TARGET and END>A>B and F(hot["loss"])>0,"seams")
    rows=[compare(data,j) for j in range(4)]
    floor=min(F(row["Q"]) for row in rows)
    demand(floor>TARGET and info==provenance(CODE,data.files),"heat margin or source drift")
    return dict(**info,passed=True,delta=hot["delta"],T=str(1/B),previous=str(1/A),
                trial=str(CASE),near=str(SMALL),cut=str(CUT),bins=BINS,rows=rows,
                Q_min=str(floor),Qc=str(TARGET),seam=str(1/END),loss=hot["loss"],
                numpy=np.__version__,scipy=scipy.__version__,threads=1,
                scope="Global separation and H_Q upper bound for signed and absolute heat.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    dest=ap.parse_args().output
    write(dest,run(dest.resolve().parent))
