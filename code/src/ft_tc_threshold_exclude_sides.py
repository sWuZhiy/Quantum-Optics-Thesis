"""One-sided ferromagnetic comparison before testing stationary fields."""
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
from ft_tc_threshold_exclude_bands import BANDS,propose,CODE as THERMAL
from ft_tc_threshold_exclude_ten import (Node,inputs,DC,beta_price,ip,N,S,fmt,positive,
    mixed,envelopes,demand,provenance,write)
from ft_tc_upper_join import verified

CODE=(*THERMAL,"threshold_exclude_sides")
# Endpoint cuts on each longitudinal half, left followed by right.
CUTS=((F(12),F(12)),(F(14),F("14.5")),(F(15),F(15)))


class Cached(Node):
    def __init__(self,tables,b):
        super().__init__(tables,b)
        self.prices={}

    def at(self,x):
        if x not in self.prices:
            self.prices[x]=super().at(x)
        return self.prices[x]


def certificate(u,v,w,eps,ref,right):
    a,b,m=u.b,v.b,w.b
    s=propose(m)
    # In both halves D(X) <= D_center(X)+eps. On the right a candidate
    # would require a high log derivative *at the center*. On the left
    # compensate only the normalization of the actual weighted traces.
    loss=eps if right else F(0)
    adjust=eps-loss
    x,z,c,gaps,trial=beta_price(u,v,w,s,loss,ref-adjust)
    delta=ip((b-a)**2/(4*a*a))
    tables={}
    for zeros in ([],[3070000],[1950000,3300000],[2800000]):
        for n in range(N,N-2*len(zeros)-1,-1):
            if n not in tables:
                tables[n]=envelopes((u,v,w),z,delta,adjust,n)
        check=[positive(q,x) for q in mixed(tables,zeros,z)]
        if min(r for r,_ in check)>0:
            return dict(beta=[str(a),str(b)],s=str(s),X=str(x),z=list(map(str,z)),
                        cc=str(c),secants=gaps,roots=zeros,reserves=[fmt(r) for r,_ in check],
                        trial=[[str(r["lo"]),str(r["hi"]),r["roots"]] for r in trial])
    raise ArithmeticError(("stationarity",str(a),str(b),right))


def run(folder):
    tables,files=inputs(folder)
    files.append(folder/"bands.json")
    info=provenance(CODE,files)
    record=verified(files[-1])
    demand(record["passed"],"base")
    ref=F(record["P0"])
    @lru_cache(maxsize=48)
    def node(b):
        return Cached(tables,b)
    def split(a,b,eps,right,depth=0):
        m=(a+b)/2
        try:
            return [certificate(node(a),node(b),node(m),eps,ref,right)]
        except ArithmeticError:
            if depth>=5:
                raise
            return split(a,m,eps,right,depth+1)+split(m,b,eps,right,depth+1)
    panels=[]
    for (start,eps),cuts,old in zip(BANDS,CUTS,record["bands"],strict=True):
        demand(list(map(F,old["delta"]))==[DC-2*eps,DC+2*eps] and
               1/F(old["T_min"])==start and start<min(cuts),"old seam")
        rows=[[],[]]
        for right,end in enumerate(cuts):
            rows[right]=dict(delta=list(map(str,(DC,DC+2*eps) if right else (DC-2*eps,DC))),
                             beta=[str(start),str(end)],T_min=str(1/end),cells=[])
        a=start
        while a<max(cuts):
            span=F(".04") if a<12 else F(".01")
            b=min([a+span]+[t for t in cuts if t>a])
            for right,end in enumerate(cuts):
                if a<end:
                    pieces=split(a,b,eps,bool(right))
                    t=a
                    for piece in pieces:
                        l,r=map(F,piece["beta"])
                        demand(l==t<r,"cell seam")
                        t=r
                    demand(t==b,"segment")
                    rows[right]["cells"].extend(pieces)
            a=b
            if a in cuts or (a*10).denominator==1:
                print(float(a),[len(q["cells"]) for q in rows],flush=True)
        panels.append(rows)
    demand(info==provenance(CODE,files),"source drift")
    return dict(**info,passed=True,P0=str(ref),bands=panels,threads=1,
                numpy=np.__version__,scipy=scipy.__version__,
                scope="All infinite-chain optical jumps below baseline at and above T_min.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    dest=ap.parse_args().output
    write(dest,run(dest.resolve().parent))
