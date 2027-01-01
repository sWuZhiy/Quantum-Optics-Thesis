"""Field interpolation of the first non-Gaussian term for size sensitivity."""
import argparse
import math
import os
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified
from ft_tc_scaleup_dyn import NAMES,SOURCES,evaluate
from ft_tc_scaleup_dyn_wick import (DEFAULT,eigenblocks,extrapolate,kernels,
                                   gaussian,contractions)

STEPS = (.001,.0001,.0001)  # beta, omega, g
TIME = (16,32,64)
HOLDOUT = (.25,.65,1.,1.35,2.2,2.55)
L = 8


def finite_difference(blocks,beta,g,m):
    db,dw,dg = STEPS
    def row(b):
        ker = kernels(blocks,b,m)
        def a(w,r):
            _,cov,_ = gaussian(ker[0],L,b,g+r*dg,1+w*dw)
            return sum(contractions(ker,L,b,cov))
        return np.array([a(0,0),a(-1,0),a(1,0),a(0,-1),a(0,1)] +
                        ([a(-1,-1),a(-1,1),a(1,-1),a(1,1)] if b==beta else []))
    v = row(beta)
    vb,va = row(beta+db),row(beta-db)
    d = (vb-va)/(2*db)
    A,E,n = v[0],-d[0],-(v[2]-v[1])/(2*dw*beta)
    grad_b = [-E,-(vb[0]+va[0]-2*A)/db**2,(-n-(d[2]-d[1])/(2*dw))/beta]
    grad_g = [(v[4]-v[3])/(2*dg),-(d[4]-d[3])/(2*dg),
              -(v[8]-v[7]-v[6]+v[5])/(4*dw*dg*beta)]
    return np.array([[A,E,n],grad_b,grad_g])


def sample(d,h,t,g):
    blocks = eigenblocks(L,d,h)
    return extrapolate(*(finite_difference(blocks,1/t,g,m) for m in TIME))


def solve(delta,label,s,ref):
    t,g,x = s["T"],s["g"],s["x_ref"]
    degree = 6 if x<.01 else 12
    grid = list(1.5*(1-np.cos(np.pi*np.arange(degree+1)/degree)))
    y = np.array([sample(float(delta),math.sqrt(x*u),t,g) for u in [*grid,*HOLDOUT]])
    fields = ("fit","fit_beta","fit_g")
    coeff,err = {},{}
    for r,f in enumerate(fields):
        fit = {k:np.polynomial.Chebyshev.fit(grid,y[:len(grid),r,j],degree)
               .convert(kind=np.polynomial.Polynomial).coef.tolist() for j,k in enumerate(NAMES)}
        residual = [evaluate(fit,u)-v for u,v in zip(HOLDOUT,y[len(grid):,r],strict=True)]
        coeff[f] = fit
        err[f] = np.max(np.abs(residual),axis=0).tolist()
    change = evaluate(coeff["fit"],1)-evaluate(coeff["fit"],0)
    drift = float(np.max(abs(change-np.array(ref["contrast"]))))
    print(delta,label,"fit residual",max(err["fit"]),"contrast drift",drift,flush=True)
    demand(max(err["fit"])<1.e-4 and drift<1.e-3,"fit for size sensitivity")
    return dict(T=t,g=g,x_ref=x,degree=degree,**coeff,error=err,
                contrast=change.tolist(),contrast_drift=drift)


def run(folder=DEFAULT):
    files = [folder/x for x in ("dynamic.json","extension.json","wick.json")]
    old,new,ref = map(verified,files)
    cases = {}
    for delta,section in (old["cases"]|new["cases"]).items():
        cases[delta] = {label:solve(delta,label,s,ref["cases"][delta][label])
                        for label,s in section.items()}
    return dict(**provenance((*SOURCES,"scaleup_dyn_wick","scaleup_dyn_next"),files),
                numpy=np.__version__,scipy=scipy.__version__,L=L,time=TIME,steps=STEPS,
                holdout=HOLDOUT,domain_u=[0.,3.],passed=True,cases=cases,
                scope="Fit coefficients logZ=A, E=-d_beta A, n=-T d_omega A. Divide by N "
                      "for log weight and by N^2 for intensive E and n. Sensitivity only.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,default=DEFAULT)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
