"""Real-field thermal transfer moments on cosine grids. No extrapolation of the photon jump."""
import argparse
import os
from pathlib import Path
if __name__ == "__main__":
    for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import scipy
import numpy as np
from ft_tc_scaleup_field_rings import levels,demand
from ft_tc_scale_field import provenance
from ft_tc_global_report import ROOT, write, sha

CODE = ("global_report","scale_field","scaleup_field_rings","threshold_moments")
OUT = ROOT/"results/runs/2027-01-02-ft-tc-threshold"
MAIN = OUT/"transfer"
# The first entry is the polynomial degree (endpoints included).
COARSE = ((24,.14,.38),(48,0.,1.64),(56,.032,.36))
FINE = ((32,.14,.38),(64,0.,1.64),(72,.032,.36))
COLD = ((14,.14,.20),(38,.25,.59),(44,.026,.094))


def nodes(k,a,b):
    q = np.cos(np.arange(k+1)*np.pi/k)
    u = a+(b-a)*.5*(1+q)
    u[0],u[-1] = b,a
    return u


def pressure(n,d,x,t):
    energies,counts = levels(n,d,np.sqrt(x))
    zero = energies.min()
    g = energies-zero
    values = np.exp(-g[None,:]/t[:,None])@counts
    return np.log(values)-zero/t


def normal(d,t):
    # Eigenvalues of the zero-field spatial transfer matrix.
    a = np.exp(-d/t)
    b = np.exp(-(.8+d)/t)
    lp = .5*(1+a+np.sqrt((1-a)**2+4*b))
    return (.2+.5*d)/t+np.log(lp),(a-b)/lp**2


def run(label,folder):
    info=provenance(CODE)
    grid=dict(coarse=COARSE,fine=FINE,cold=COLD)[label]
    fields,x,temps = [nodes(*s) for s in grid]
    folder.mkdir(parents=True,exist_ok=True)
    path = folder/(label+".npz")
    meta = folder/(label+".json")
    demand(not path.exists() and not meta.exists(),"choose fresh output")
    nz = np.arange(3,13)
    logz = np.empty((len(nz),len(fields),len(x),len(temps)))
    stats=[]
    for p,j in enumerate(nz):
        n=int(j)
        for i,d in enumerate(fields):
            for k,w in enumerate(x):
                logz[p,i,k] = pressure(n,d,w,temps)
        lp,rho = normal(fields[:,None],temps[None,:])
        err=np.max(abs(logz[p,:,-1]-n*lp-np.log1p(rho**n))) if grid[1][1]==0 else None
        if err is not None:
            demand(err<1.e-12,"zero-field analytic test")
        stats.append(dict(n=n,zero=err))
        print(label,n,err,flush=True)
    demand(np.isfinite(logz).all() and info==provenance(CODE),"data or source drift")
    with path.open("xb") as stream:
        np.savez_compressed(stream,d=fields,x=x,t=temps,n=nz,logz=logz)
    return dict(**provenance(CODE,[path]),passed=True,grid=grid,checks=stats,
                scipy=scipy.__version__,numpy=np.__version__,threads=1,
                scope="Log thermal traces of periodic rings 3..12. Point data, not directed intervals.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--label",choices=("coarse","fine","cold"),required=True)
    cli.add_argument("--output",type=Path,required=True)
    a=cli.parse_args()
    f=a.output.resolve()
    write(f/(a.label+".json"),run(a.label,f))
