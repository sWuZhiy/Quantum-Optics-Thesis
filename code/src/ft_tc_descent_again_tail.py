"""Join the flip-count pressure comparison to the higher-temperature result."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import os
from pathlib import Path
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"
import numpy as np
import scipy

from ft_tc_descent_again_cover import (SOURCES,DC,REF,B1,EPS,load,demand,write,verified,provenance)
from ft_tc_descent_again_long import LongPoint,slab

CODE=(*SOURCES,"descent_again_long","descent_again_tail")
PANELS=((F("10.4"),EPS),(F("11.25"),EPS/10))


def propose(b):
    ys=[.404,.416,.4218,.4247,.4264]
    return F(round(float(np.interp(float(b),[8,9,10,11,12],ys))*10**5),10**5)


def run(folder):
    tables,files=load(folder)
    files.append(folder/"cover.json")
    info=provenance(CODE,files)
    high=verified(files[-1])
    demand(high["passed"] and F(high["max_beta"])==B1==8 and F(high["eps"])==EPS
           and F(high["P0_lower"])==REF and list(map(F,high["d"]))==[DC-2*EPS,DC+2*EPS],
           "higher temperature")
    @lru_cache(maxsize=48)
    def node(b):
        return LongPoint(tables,b)
    def visit(a,b,eps,depth=0):
        m=(a+b)/2
        try:
            return [slab(node(a),node(b),node(m),propose(m),eps,REF)]
        except ArithmeticError as err:
            if depth>=9:
                raise ArithmeticError((a,b,err)) from err
            return visit(a,m,eps,depth+1)+visit(m,b,eps,depth+1)
    out=[]
    left=B1
    for end,eps in PANELS:
        start=left
        rows=[]
        while left<end:
            right=min(end,left+F(".1"))
            pieces=visit(left,right,eps)
            for row in pieces:
                a,b=map(F,row["beta"])
                demand(a==left<b,"interval gap")
                left=b
            demand(left==right,"interval endpoint")
            rows.extend(pieces)
            print(float(eps),float(left),len(rows),flush=True)
        out.append(dict(d=[str(DC-2*eps),str(DC+2*eps)],beta=list(map(str,(start,end))),
                        T_min=str(1/end),rows=rows))
    demand(info==provenance(CODE,files),"source drift")
    return dict(**info,passed=True,panels=out,numpy=np.__version__,scipy=scipy.__version__,threads=1,
                scope="Pressure and flip moments, infinite-chain P<P0 above both stated minima.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    path=p.parse_args().output
    write(path,run(path.resolve().parent))
