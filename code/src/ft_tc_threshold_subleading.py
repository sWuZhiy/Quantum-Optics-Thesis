"""Next correction to the essential singularity, from dispersion derivatives only."""
import argparse
import json
from pathlib import Path
import numpy as np
from numpy.polynomial import Chebyshev, Polynomial
from ft_tc_threshold_laplace import (CODE as PREV, check, write, data_source, expansion, nodes)
from ft_tc_threshold_moments import OUT
from ft_tc_global_report import ROOT,sha

CODE=(*PREV,"threshold_subleading")
LAP=OUT/"band/laplace.json"


def samples(d,D,step,kmax,n):
    a=expansion(d,D,step,kmax,n)
    w=nodes(n,0,kmax**2)
    e,b=[Chebyshev.fit(w,a[j],n,domain=(0,kmax**2)).convert(kind=Polynomial).coef
         for j in ("energies","responses")]
    A,c,z=e[1:4]
    q,r,v=-b[1:4]  # x times the derivative of a, c4 and c6
    a["s"]=-.75*c/A**2
    a["c6"]=z
    # x d_x of (-15 c6 / (8 a^3) + 3 c4^2/a^4)
    a["V"]=-15/8*(v-3*z*q/A)/A**3+6*c*(r-2*c*q/A)/A**4
    return a


def prediction(center,D,step,kmax,n,delta,m):
    u=nodes(m,-1,1)
    rows=[samples(center+w*delta,D,step,kmax,n) for w in u]
    def local(key):
        vals=[q[key] for q in rows]
        return Chebyshev.fit(u,vals,m).convert(kind=Polynomial).coef/(delta**np.arange(m+1))
    g,g1,g2=local("gap")[:3]
    L,L1,L2=local("L")[:3]
    _,b1,b2,b3=local("B")[:4]
    U,U1=local("U")[:2]
    A,A1=local("a")[:2]
    k,k1=local("kappa")[:2]
    s,V=local("s")[0],local("V")[0]
    r=b1/L
    h=(b2-L1*r+U*r**2)/L
    j=(b3-L1*h-L2*r+2*U*r*h+U1*r*r+V*r**3)/L
    c1=(L1/L-k1/k-g1/g-.5*A1/A+2.5*h/r-g2/r+g1*h/r**2
        -g*(h*h/r**3-j/r**2)+r*(s-2*U/L-1.5/g))
    return dict(rows=rows,D=D,step=step,kmax=kmax,n=n,halfwidth=delta,m=m,
                V=V,s=s,b3=b3,r1=r,r2=h,r3=j,c1=c1)


def run():
    info=data_source(CODE,[LAP])
    v=json.loads(LAP.read_bytes())
    check(v["passed"] and all(sha(ROOT/w)==h for w,h in v["hashes"].items()),"calibration")
    center=v["center"]
    u=[]
    for setup in ((7,.0005,.34,7,.011,8),(9,.00045,.32,8,.008,10),
                  (10,.0004,.28,8,.009,10),(12,.00045,.32,9,.012,10)):
        a=prediction(center,*setup)
        print(a["D"],a["c1"],a["V"],a["r3"],flush=True)
        u.append(a)
    c=u[-1]["c1"]
    rows=[]
    for q in v["comparisons"]:
        p=q["prediction"]
        err=q["log_ratio"]-c*q["z"]
        if p['D']==12:
            print(p['delta'],err,flush=True)
        rows.append(dict(d=p["delta"],D=p["D"],log_error=err,z=q["z"],
                         old_log_error=q["log_ratio"]))
    check(info==data_source(CODE,[LAP]),"input drift")
    return dict(**info,passed=True,settings=u,errors=rows,scope="Next coefficient derived "
        "on one isolated tangent branch. Numerical differences of log heights are model checks.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
