"""Wider interval: positive temperature gap and an explicit heat-peak loss."""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import os
import argparse
if __name__=="__main__":
    for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[k]="1"

import numpy as np
import scipy
from ft_tc_threshold_exclude_witness import (CODE as BOTH,write,verified,provenance,
    demand,Data,D,END,TARGET,corners,support)
from ft_tc_threshold_exclude_heat import box
from ft_tc_threshold_exclude_rect import B0,LIMIT,propose

CODE=(*BOTH,"threshold_exclude_sharp")
HOT=F("7.25")
LOSS=F(".0045")
MAX=F(".00337")


def tighten(data,j,a,b,prior=None):
    cap=min(data.slopes[j:j+2])*LIMIT**2-LOSS
    if prior is None:
        points,center=corners(data,j,a,b)
        s=propose(center.b)
        vals,trials=support(points,center,s)
    else:
        points=[data.at(i,t) for t in (a,b) for i in (2*j,2*j+2)]
        demand(list(map(F,prior["beta"]))==[a,b],"inherited rectangle")
        vals=[(F(p["m"]),F(p["chord"])) for p in prior["ends"]]
        trials=None
        s=F(prior["s"])
    X=F(min((cap-v)/m for m,v in vals)*10**8//1-1,10**8)
    demand(s<X<min(p.edge for p in points),"field order")
    cert=[]
    for p,(m,c) in zip(points,vals,strict=True):
        demand(m*X+c<cap,"optical test")
        cert.append(dict(**p.exclude(X,m),chord=str(c)))
    return dict(beta=[str(a),str(b)],s=str(s),X=str(X),cap=str(cap),trials=trials,ends=cert)


def run(folder):
    data=Data(folder)
    data.files.extend([folder/"witness.json",folder/"rect.json",folder/"heat.json"])
    info=provenance(CODE,data.files)
    witness,base,old=map(verified,data.files[-3:])
    demand(witness["passed"] and base["passed"] and old["passed"] and
           witness["delta"]==base["delta"]==old["delta"]==list(map(str,D[::2])) and
           F(witness["Q_min"])>MAX>TARGET==F(old["upper"]) and
           F(old["T_max"])==F(base["T_min"])==1/END and 1/END<1/HOT<F(witness["T"]),
           "support")
    cap=min(data.slopes)*LIMIT**2-LOSS
    gain=cap/3-B0*(8*cap**2/45+(F(".8")+D[-1])**2/12)
    demand(gain>0 and cap>0 and LOSS>F(base["loss"]),"analytic tail")
    def warm(j,a,b,prior=None,depth=0):
        try:
            return [tighten(data,j,a,b,prior)]
        except ArithmeticError as err:
            if depth==6:
                raise ArithmeticError((a,b,j,err)) from err
            u=(a+b)/2
            return warm(j,a,u,None,depth+1)+warm(j,u,b,None,depth+1)
    def cold(j,a,b,depth=0):
        try:
            return [box(data,j,a,b,MAX)]
        except ArithmeticError as err:
            if depth==5:
                raise ArithmeticError((a,b,j,err)) from err
            u=(a+b)/2
            return cold(j,a,u,depth+1)+cold(j,u,b,depth+1)
    lower=[]
    for j in range(4):
        a=1/END
        band=[]
        while a<1/HOT:
            b=min(1/HOT,a+F(".002"))
            band.extend(cold(j,a,b))
            a=b
        lower.append(band)
        print("heat",j,len(band),flush=True)
    upper=[[] for _ in lower]
    # Process the original rectangles in inverse-temperature order to
    # share endpoint pressures, then refine only if the new trial is too weak.
    jobs=sorted((F(r["beta"][0]),F(r["beta"][1]),j,r)
                for j,panel in enumerate(base["panels"]) for r in panel if F(r["beta"][1])<=HOT)
    for i,(a,b,j,r) in enumerate(jobs):
        upper[j].extend(warm(j,a,b,r))
        if i%20==0:
            print("light",i,len(jobs),flush=True)
    for bands,key,start,end in ((lower,"T",1/END,1/HOT),(upper,"beta",B0,HOT)):
        for band in bands:
            t=start
            for row in band:
                a,b=map(F,row[key])
                demand(a==t<b,"temperature coverage")
                t=b
            demand(t==end,"endpoint")
    demand(info==provenance(CODE,data.files),"source drift")
    return dict(**info,passed=True,delta=witness["delta"],loss=str(LOSS),Qcold=str(MAX),
                TP_max=str(1/END),TQ_min=str(1/HOT),gap=str(1/HOT-1/END),hot=str(gain),
                heat=lower,optical=upper,numpy=np.__version__,scipy=scipy.__version__,
                threads=1,scope="Temperature-gap and heat-peak optical loss, all global choices.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    dest=ap.parse_args().output
    write(dest,run(dest.resolve().parent))
