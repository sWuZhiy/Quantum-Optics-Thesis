"""Blinded thermometry on a finite Dicke-Ising ring.

The two hypotheses fix the SAME Hamiltonian. A cavity receiver can only
lose trace distance compared with the full energy distribution. The
reported numbers refer to truncated Fock spaces, not an infinite cutoff.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform

if __name__=="__main__":
    import faulthandler
    faulthandler.enable()
    for var in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[var] = "1"

import numpy as np
import scipy
from scipy.linalg import eigvalsh
from scipy.optimize import brentq

from ft_tc_deep_light12_safe import safe_spectrum
from ft_tc_low_photon import require

# Frozen precision. Compared against the full interval station enclosures
# by strong_discrimination. Columns are T, g, P, Q.
SETTINGS = {
    "0.3985":dict(P=(.1250749834575,.54734507172,.00093846336745,1.107814907e-6),
                  Q=(.1451378005783,.54725613228,.00068570548083,2.4191291686e-6),
                  joint=(.1386212375228,.54729426318,.00084051498975,2.1666421928e-6)),
    "0.3995":dict(P=(.1253733294911,.54757323424,.00040493568139,4.8165325951e-7),
                  Q=(.1383994052537,.54752483025,.00031510669635,7.951022747e-7),
                  joint=(.1337070488021,.54754592572,.00037257496342,7.3156112076e-7))}
BASE = "d6bada40314991b62e0dc9ec17f395e0974ac9aa"
MODULES = ("strong_signal","deep_light12_safe","deep_light12","deep_light","low_photon")
CUTS = (24,30)
SIZES = (6,8,10,12)
ERROR = .05


def overlap(w,eps=ERROR):
    """Classical equal-prior error bounds for m independent copies.

    Use the squared Hellinger chord directly, including small tails.
    """
    require(0<eps<.5 and np.all(w>=0) and np.max(abs(w.sum(axis=1)-1))<2e-11,"probabilities")
    chord = .5*np.sum((np.sqrt(w[1])-np.sqrt(w[0]))**2)
    tv = .5*np.sum(abs(w[1]-w[0]))
    require(0<chord<=tv<=math.sqrt(chord*(2-chord))+1e-13,"TV")
    cost = -math.log1p(-chord)
    return dict(tv=tv,pe=(1-tv)/2,cost=cost,
                necessary=math.ceil(-math.log(4*eps*(1-eps))/(2*cost)),
                sufficient=math.ceil(-math.log(2*eps)/cost))


def contrast(s,t,h):
    w = np.array([s.probabilities(t-h),s.probabilities(t+h)])
    return np.einsum("i,ij->j",w[1]-w[0],s.values[:,:3],optimize=False)


def measure(s,t,h,p,q):
    w = np.array([s.probabilities(t-h),s.probabilities(t+h)])
    y,z,u = contrast(s,t,h)
    rho = s.trace(w)
    field = .5*sum(abs(eigvalsh(rho[1]-rho[0],driver="evr")))
    full = overlap(w)
    number = overlap(np.diagonal(rho,axis1=1,axis2=2))
    beta = 2*h/((t-h)*(t+h))
    jeff = s.n*beta*u
    require(number["tv"]<=field+1e-12 and field<=full["tv"]+1e-12,"channel")
    require(number["cost"]<=full["cost"]+1e-16,"affinity")
    require(4*full["tv"]*math.atanh(full["tv"])<=jeff+1e-15,"relative entropy")
    half = contrast(s,t,h/2)
    return dict(tau=h,Y=y,Z=z,U=u,Y_ratio=y/p,U_ratio=u/q,
                halving=(half/np.array([y,z,u])).tolist(),total=full,
                number=number,field_tv=field,J_sum=jeff),rho


def station(n,d,label):
    t,g,p,q = SETTINGS[d][label]
    history,dist = [],[]
    for l in CUTS:
        s = safe_spectrum(n,float(d),g,l,verbose=n==12)
        center = s.probabilities(t)
        avg = np.einsum("i,ij->j",center,s.values)
        states = []
        rows = {}
        for i,k,target in ((0,"Y",p),(2,"U",q)):
            h = brentq(lambda h:contrast(s,t,h)[i]-target,0,.01,xtol=1e-16)
            row,rho = measure(s,t,h,p,q)
            require(abs(row[k+"_ratio"]-1)<1e-7,"match")
            rows[k]=row
            states.extend(rho)
        history.append(dict(levels=l,dimension=int(s.multiplicity.sum()),rows=len(s.e),
                            center=avg[:3].tolist(),virial=s.virial_error,matches=rows))
        if l==CUTS[0]:
            previous = np.pad(states,((0,0),(0,CUTS[1]-l),(0,CUTS[1]-l)))
        else:
            dist=[.5*sum(abs(eigvalsh(a-b,driver="evr"))) for a,b in zip(previous,states,strict=True)]
        del s
    drift=[]
    for k in ("Y","U"):
        a,b=[u["matches"][k] for u in history]
        drift.extend(abs(a[j]/b[j]-1) for j in ("tau","field_tv","Y","U"))
        drift.extend(abs(a[j]["cost"]/b[j]["cost"]-1) for j in ("number","total"))
    return dict(N=n,delta=d,station=label,T=t,g=g,P=p,Q=q,coarse=history[0],fine=history[1],
                max_trace_distance=max(dist),max_relative=max(drift))


def run(d,label):
    rows=[]
    for n in SIZES:
        r=station(n,d,label)
        rows.append(r)
        print(n,r["max_trace_distance"],r["max_relative"],flush=True)
    folder=Path(__file__).resolve().parent
    hashes={"code/src/ft_tc_"+k+".py":hashlib.sha256(
        (folder/("ft_tc_"+k+".py")).read_bytes()).hexdigest() for k in MODULES}
    return dict(base=BASE,seed=None,J="-0.2",omega="1",error=ERROR,
                hashes=hashes,python=platform.python_version(),numpy=np.__version__,
                scipy=scipy.__version__,driver="evr",blas_threads=1,rows=rows,
                passed=all(z["max_relative"]<1e-5 and z["max_trace_distance"]<1e-6 for z in rows))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--delta",required=True,choices=list(SETTINGS))
    cli.add_argument("--station",required=True,choices=("P","Q","joint"))
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data=run(args.delta,args.station)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open("x",encoding="utf-8",newline="\n") as out:
        json.dump(data,out,indent=2,allow_nan=False)
        out.write("\n")
    require(data["passed"],"cutoff comparison")
