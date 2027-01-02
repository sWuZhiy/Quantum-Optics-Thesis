"""Enclose photon jump, threshold coupling and heat at one common temperature."""
import argparse
from fractions import Fraction as F
import os
from pathlib import Path
if __name__=="__main__":
    for k in ("MKL_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[k]="1"

import numpy as np
import scipy
from ft_tc_threshold_exclude_witness import (B,A,BINS,CASE,SMALL,S,ip,verified,Data,D,
    demand,write,provenance,normal_bound,positive,roots,fit,lower_polynomial)
from ft_tc_threshold_exclude_sharp import CODE as SHARP
from ft_tc_threshold_exclude_rect import LIMIT

CODE=(*SHARP,"threshold_exclude_reading")
LEFT=F(".318")
RIGHT=F(".331")
WARM=F("5.825")
PAD=F(".000004")


def normal_upper(a,b):
    best=[]
    for j in range(BINS):
        lo=a+(b-a)*j/BINS
        hi=lo+(b-a)/BINS
        p,h=normal_bound(B,lo,hi)
        q=normal_bound(WARM,lo,hi)[0]
        best.append(((q-p)*ip(WARM/(B-WARM))-h).hi)
    return F(max(best),S)


def low(pt,m):
    z=ip(B*m)
    zeros=roots(fit(pt.moments(LEFT)),ip(LEFT*B*m).exp().lo/S)
    poly=lower_polynomial(pt.lines,zeros,z)
    y=[int(v*LEFT**j//1) for j,v in enumerate(poly)]
    margin,n=positive(y,SMALL/LEFT)
    demand(margin>0 and pt.edge==1,"lower optical cut")
    return dict(roots=zeros,margin=str(F(margin,S)),pieces=n,m=str(m))


def panel(data,j,row):
    pts=[]
    trials=[]
    ms=[]
    before=[]
    after=[]
    high=[]
    for k,c in enumerate(row["interior"]):
        node=2*(j+k)
        p=data.at(node,B)
        m=F(c["support"])
        price=F(c["m"])
        demand(price+F(c["chord"])/SMALL==m,"normal compensation")
        a=low(p,price)
        b=p.exclude(RIGHT,m)
        upper=p.exclude(LEFT,m+PAD)
        ms.append(m)
        high.append(m+PAD+F(c["chord"])/LEFT)
        before.append(F(row["before"][k]["m"]))
        g=data.at(node,WARM)
        trial=g.at(LEFT)
        for addition in (1,2,4,8,16):
            cost=trial["hi"]+F(addition,10**6)
            try:
                test=g.exclude(LEFT,cost)
                break
            except ArithmeticError:
                if addition==16:
                    raise
        pts.append(g)
        after.append(cost)
        trials.append(dict(low=a,high=b,upper=upper,warmer=test))
    w=data.at(2*j+1,WARM)
    deficit=F((pts[0].normal+pts[1].normal-2*w.normal).hi,S)
    demand(deficit>=0 and min(x-y for x,y in zip(ms,before))>0 and
           min(x-y for x,y in zip(after,ms))>0,"secant signs")
    norm_hi=normal_upper(D[2*j],D[2*j+2])
    down=F(row["normal"])+A/(A-B)*(LEFT*min(x-y for x,y in zip(ms,before))-F(row["defect"]))
    up=norm_hi+WARM/(B-WARM)*(RIGHT*max(x-y for x,y in zip(after,ms))+deficit)
    p=min(data.slopes[j:j+2])*LIMIT**2
    dloss=p-RIGHT*max(high)
    demand(F(row["Q"])<down<up and dloss>F(".021"),"ordered window")
    print(j,float(down),float(up),float(dloss),flush=True)
    return dict(delta=row["delta"],checks=trials,M=[str(min(ms)),str(max(high))],
                loss=str(dloss),Q=[str(down),str(up)],normal=str(norm_hi),chord=str(deficit))


def run(folder):
    data=Data(folder)
    data.files.extend([folder/"witness.json",folder/"sharp.json"])
    info=provenance(CODE,data.files)
    witness,sharp=map(verified,data.files[-2:])
    demand(witness["passed"] and sharp["passed"] and F(witness["T"])==1/B and
           F(witness["previous"])==1/A and F(witness["trial"])==CASE and
           SMALL<F(witness["cut"])<LEFT<CASE<RIGHT and WARM<B<A,"input")
    rows=[panel(data,j,row) for j,row in enumerate(witness["rows"])]
    m=min(F(row["M"][0]) for row in rows)
    u=max(F(row["M"][1]) for row in rows)
    p,q=LEFT*m,RIGHT*u
    gl,gu=F(".474"),F(".477")
    demand(16*u*gl**2<1<16*m*gu**2 and info==provenance(CODE,data.files),"coupling")
    return dict(**info,passed=True,delta=witness["delta"],T=str(1/B),warmer=str(1/WARM),
                x=list(map(str,(LEFT,RIGHT))),g=list(map(str,(gl,gu))),M=list(map(str,(m,u))),
                P=list(map(str,(p,q))),Q=[str(min(F(r["Q"][0]) for r in rows)),
                str(max(F(r["Q"][1]) for r in rows))],loss=str(min(F(r["loss"]) for r in rows)),
                rows=rows,numpy=np.__version__,scipy=scipy.__version__,threads=1,
                scope="Thermodynamic jump and latent heat at fixed T for all longitudinal fields.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    dest=ap.parse_args().output
    write(dest,run(dest.resolve().parent))
