"""Thermal first variation at a fixed zero-temperature stationary point.

Unlike subtracting two nearly equal photon densities, the Boltzmann
factor is removed before summing levels.  This computes the linear
variation in thermal pressure, not an exact finite-T coexistence peak.
"""
import argparse
import json
import os
from pathlib import Path

if __name__=="__main__":
    for k in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[k]="1"

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq

from ft_tc_global_report import write
from ft_tc_scale_field import provenance
from ft_tc_scaleup_field_rings import demand,sha,sectors,levels


def excitations(n,h,d):
    energy,grad,weight=[],[],[]
    for mult,b,z,x in sectors(n):
        diag=-.2*b+.5*d*z
        a=np.zeros((len(b),len(b)),order="F")
        np.fill_diagonal(a,diag)
        a[x.shape[1]:,:x.shape[1]]=-(h/2)*x
        vals,v=eigh(a,driver="evr",lower=True,overwrite_a=True,check_finite=False)
        shifted=(vals-(v*v).T@diag)/(2*h*h)
        energy.extend(vals)
        grad.extend(shifted)
        weight.extend([mult]*len(b))
    e,u,w=map(np.asarray,(energy,grad,weight))
    i=int(np.argmin(e))
    mask=np.arange(len(e))!=i
    demand(w[i]==1 and w.sum()==2**n,"ground multiplicity")
    return e[mask]-e[i],u[mask]-u[i],w[mask]


def thermal_projection(temperature,gap,excited):
    """Scaled pressure correction, x derivative and T derivatives."""
    e,u,w=excited
    t=temperature
    s=np.exp(-(e-gap)/t)*w
    y=np.exp(-gap/t)
    total=s.sum()
    slope=s@u
    delta=(e-gap)/(t*t)
    dt=s@delta
    beta=gap/(t*t)
    z=1+y*total
    pressure=np.log1p(y*total)/y if y>1e-280 else total
    dp=(dt+total*beta)/z-pressure*beta
    dx=-slope/z
    dxt=-(s*delta)@u/z+slope*y*(dt+total*beta)/(z*z)
    return np.array([t*pressure,dx,pressure+t*dp,dxt])


def analyze(n,case):
    d,h,x,k=map(case.__getitem__,("delta","h","x","kappa"))
    ordered=excitations(n,h,d)
    j=np.argmin(ordered[0])
    gap,grad=ordered[0][j],ordered[1][j]
    demand(abs(gap-case["gap"])<1e-11 and abs(grad-case["gap_x"])<1e-10,"gap reduction")
    demand(ordered[2][j]==1 and np.partition(ordered[0],1)[1]>gap+1e-6,"first state")
    levels0,w=levels(n,d,0)
    mask=levels0>levels0.min()+1e-10
    e0=levels0[mask]-levels0.min()
    normal=e0,0*e0,w[mask]
    demand(gap<e0.min() and 0<k<1,"cold ordering")

    def test(t):
        a,b,da,db=(thermal_projection(t,gap,ordered)-thermal_projection(t,gap,normal))/n
        u=(x*b-(1-k)*a)/k
        du=(x*db-(1-k)*da)/k
        return u,gap*u+t*t*du

    record=dict(n=n,delta=d,full_gap=gap,full_derivative=grad,
                single_level_limit=-x*grad/(n*k),T_scale=-x*grad/(1-k))
    if grad<0:
        lo=1e-6
        hi=.09
        demand(test(lo)[1]>0 and test(hi)[1]<0,"activation bracket")
        t=brentq(lambda y:test(y)[1],lo,hi,xtol=1e-14)
        u=test(t)[0]
        log=np.log10(u)-gap/(t*np.log(10.))
        record.update(T_linear=t,log10_increase=log,scaled_increase=u)
    return record


def run(folder):
    manifest=folder/"SHA256SUMS"
    files=[manifest]
    samples=[]
    limits=[]
    for line in manifest.read_text(encoding="ascii").splitlines():
        digest,name=line.split()
        f=folder/name
        meta=json.loads(f.read_bytes())
        demand(sha(f)==digest and meta["passed"],"remote hash or job")
        demand(meta["hashes"]["code/src/ft_tc_scaleup_field_gap.py"]==
               sha(Path(__file__).with_name("ft_tc_scaleup_field_gap.py")),"source drift")
        files.append(f)
        n=meta["n"]
        limits.append(dict(n=n,delta=meta["root"]["delta"],h=meta["root"]["h"],
                           gap=meta["root"]["gap"]))
        if n in (10,12,14):
            for v in meta["cases"]:
                if v["delta"]>.2:
                    continue
                z=analyze(n,v)
                samples.append(z)
                print(n,z["delta"],z.get("T_linear"),z.get("log10_increase"),flush=True)
    demand([z["n"] for z in limits]==[9,10,11,12,13,14,16,18,20,22],"lengths")
    return dict(**provenance(("scaleup_field_rings","scaleup_field_gap","scaleup_field_activation",
                "global_report","scale_field"),files),passed=True,thresholds=limits,
                comparisons=samples,scope="First variation in the thermal pressure at fixed n. "
                "No error interval on the full finite-temperature maximum.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run((args.output.parent/"gaps").resolve()))
