"""Finite-field nonzero-mode fits for wider, externally supplied sections."""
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
from ft_tc_scaleup_dyn import (BETA_STEP,G_STEP,SOURCES,LENGTHS,NAMES,unpack,evaluate,determinant,
                               zero_field_table,ring_states,spectral_table)

# Frozen anchors (T, h, g) of the wider-field scan, no root finding here.
REFS = {
    "0.3": dict(P=(.0930748985,.4747414288,.5234915904),
                joint=(.1744405458,.4343412257,.5225161165),
                Q=(.1977334706,.384755056,.5217341814)),
    "0.35":dict(P=(.1100625246,.3479315512,.535962506),
                joint=(.1712288964,.3186767899,.5353868936),
                Q=(.1904082959,.280241266,.534928469))}
DEGREE = 13
EXPLICIT = 36
ORDER = 10


def sample(length,delta,beta,g,h,full):
    blocks = ring_states(length,delta,h)

    def calc(b,gg,head=EXPLICIT,order=ORDER):
        tab = base if b==beta else spectral_table(blocks,length,b)
        return determinant(tab,b,gg,explicit=head,order=order)

    base = spectral_table(blocks,length,beta)
    values,gap = calc(beta,g)
    out = dict(values=unpack(values),gap=float(gap))
    if not full:
        return out
    ref,_ = calc(beta,g,2*EXPLICIT,ORDER+2)
    out["tail_drift"] = unpack(abs(values-ref))
    b_grad = (calc(beta+BETA_STEP,g)[0]-calc(beta-BETA_STEP,g)[0])/(2*BETA_STEP)
    out["E_derivative_check"] = abs(float(b_grad[0]+values[1]))
    b_grad[0] = -values[1]
    out["grad_beta"] = unpack(b_grad)
    grad = (calc(beta,g+G_STEP)[0]-calc(beta,g-G_STEP)[0])/(2*G_STEP)
    out["grad_g"] = unpack(grad)
    return out


def fit_values(x,v):
    return {k:np.polynomial.Chebyshev.fit(x,v[:,j],DEGREE)
            .convert(kind=np.polynomial.Polynomial).coef.tolist() for j,k in enumerate(NAMES)}


def solve(delta,label,anchor):
    t,h,g = anchor
    beta = 1/t
    grid = 1.5*(1-np.cos(np.pi*np.arange(2*DEGREE+1)/(2*DEGREE)))
    all_u = grid.tolist()+[1.]
    exact = determinant(zero_field_table(float(delta),beta),beta,g,explicit=EXPLICIT)[0]
    history,previous = [],None
    for length in LENGTHS:
        points = [sample(length,float(delta),beta,g,h*math.sqrt(u),
                         length==LENGTHS[-1] and i%2==0) for i,u in enumerate(all_u)]
        values = np.array([list(a["values"].values()) for a in points])
        check = dict(L=length,zero_drift=unpack(abs(values[0]-exact)),
                     at_coexistence=unpack(values[-1]),contrast=unpack(values[-1]-values[0]),
                     min_gap=min(a["gap"] for a in points))
        if previous is not None:
            check["drift"] = unpack(abs(values-previous).max(axis=0))
            check["contrast_drift"] = unpack(abs(values[-1]-values[0]-previous[-1]+previous[0]))
        history.append(check)
        previous = values
    records = points[::2]
    fit = fit_values(grid[::2],values[::2])
    fit_beta,fit_g = [fit_values(grid[::2],np.array([list(a[key].values()) for a in records]))
                      for key in ("grad_beta","grad_g")]
    residual = np.array([evaluate(fit,u)-v for u,v in zip(all_u,values,strict=True)])
    err = np.abs(residual).max(axis=0)
    tail = np.max([list(row["tail_drift"].values()) for row in records],axis=0)
    largest = max(row["E_derivative_check"] for row in records)
    print(delta,label,"log ratio",float(values[-1,0]-values[0,0]),
          "length",max(history[-1]["drift"].values()),
          "fit",max(err),"tail",max(tail),"E check",largest,flush=True)
    demand(history[-1]["min_gap"] > .35 and np.max(err) < 1.e-7 and np.max(tail)<1.e-10
           and max(history[-1]["drift"].values()) < 2.e-6 and largest < 1.e-7,
           "extended dynamical consistency")
    shift = float(values[-1,0]-values[0,0])
    return dict(T=t,g=g,x_ref=h*h,fit=fit,fit_beta=fit_beta,fit_g=fit_g,
                history=history,u=all_u,points=points,holdout=all_u[1::2],fit_drift=unpack(err),
                tail_drift=unpack(tail),E_derivative_check=largest,exact_zero=unpack(exact),
                log_weight_shift=shift,weight_factor=math.exp(shift))


def run():
    data = {delta:{label:solve(delta,label,stations[label]) for label in ("joint","P","Q")}
            for delta,stations in REFS.items()}
    return dict(**provenance((*SOURCES,"scaleup_dyn_extension")),numpy=np.__version__,
                scipy=scipy.__version__,lengths=LENGTHS,explicit=EXPLICIT,order=ORDER,
                degree=DEGREE,domain_u=[0.,3.],beta_step=BETA_STEP,g_step=G_STEP,
                references=REFS,cases=data,passed=True,
                scope="Fixed anchors supplied as (T,h,g). No root finding or thermodynamic "
                      "certification. See dynamic.json for coefficient definitions.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run())
