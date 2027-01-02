"""Join shorter-temperature exclusions to the previous infinite-chain tail."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import math
import os

if __name__=="__main__":
    for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[k]="1"

import numpy as np
import scipy
from ft_tc_threshold_exclude_ten import (inputs,Node,DC,BASE,write,demand,provenance,
    slab,CODE as THERMAL)
from ft_tc_threshold_exclude_ground import DS,REF,verified
from ft_tc_descent_again_cover import EPS


CODE=(*THERMAL,"threshold_exclude_bands")
BANDS=((F("11.3"),EPS),(F("13.5"),EPS/10),(F("14.5"),EPS/100))


def propose(b):
    x=.42796-.00152*math.exp((12-float(b))*.69)
    return F(round(x*10**7),10**7)


def run(folder):
    tables,files=inputs(folder)
    files.extend([folder/"ground.json",BASE/"tail.json"])
    info=provenance(CODE,files)
    reference,tail=map(verified,files[-2:])
    p0=F(reference["P0"])
    demand(p0>REF and reference["passed"] and tail["passed"] and
           list(map(F,reference["delta"]))==list(DS) and
           list(map(F,tail["panels"][0]["d"]))==list(DS),"old support")
    a0=1/F(tail["panels"][0]["T_min"])
    demand(a0==F("10.4") and list(DS)==[DC-2*EPS,DC+2*EPS],"seam")
    @lru_cache(28)
    def get(b):
        return Node(tables,b)
    def visit(a,b,eps,depth=0):
        m=(a+b)/2
        try:
            return [slab(get(a),get(b),get(m),propose(m),eps,p0)]
        except ArithmeticError as exc:
            if depth>=5:
                raise ArithmeticError((a,b,eps,exc)) from exc
            return visit(a,m,eps,depth+1)+visit(m,b,eps,depth+1)
    bands=[]
    a=a0
    for end,eps in BANDS:
        begin=a
        rows=[]
        while a<end:
            step=F(".04") if a<12 else F(".025") if a<13 else F(".01")
            b=min(end,a+step)
            cells=visit(a,b,eps)
            for row in cells:
                l,r=map(F,row["beta"])
                demand(a==l<r,"cell")
                a=r
            rows.extend(cells)
            demand(a==b,"segment")
            if len(rows)%10==0 or a==end:
                print(float(a),len(rows),flush=True)
        bands.append(dict(delta=list(map(str,(DC-2*eps,DC+2*eps))),
                          beta=list(map(str,(begin,end))),T_min=str(1/end),rows=rows))
    demand(info==provenance(CODE,files),"source drift")
    return dict(**info,passed=True,P0=str(p0),bands=bands,numpy=np.__version__,
                scipy=scipy.__version__,threads=1,scope="Global P<P0 above each T_min.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    dest=p.parse_args().output
    write(dest,run(dest.resolve().parent))
