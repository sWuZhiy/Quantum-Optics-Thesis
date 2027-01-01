"""First correction beyond the Gaussian modes on the two smallest test rings."""
import argparse
import math
import os
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from scipy.special import logsumexp
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified
from ft_tc_scaleup_dyn import SOURCES,ring_states,STRONG
from ft_tc_scaleup_dyn_bench import evaluate
from ft_tc_scaleup_dyn_wick import DEFAULT,eigenblocks,slopes,extrapolate

RULES = ("static","gaussian","coarse_time","exponential","linear")
INTERVALS = 64
CUT = 3.
TIME = (12,24,48,96)


def cc(order):
    """Even Clenshaw-Curtis rule mapped to positive fields."""
    theta = np.pi*np.arange(order+1)/order
    w = np.ones(order+1)
    for k in range(1,order//2):
        w -= 2*np.cos(2*k*theta)/(4*k*k-1)
    w = (w-np.cos(order*theta)/(order*order-1))*CUT/order
    w[[0,-1]] *= .5
    demand(min(w)>0 and abs(sum(w)-CUT)<1.e-13,"quadrature")
    return .5*CUT*(1-np.cos(theta)),w


def dress(base,coeff,n,linear):
    a,e,y = coeff
    r = a/n
    demand(1+r>0,"linear correction not positive")
    denom = n*n*(1+r if linear else 1.)
    return base+np.array([math.log1p(r) if linear else r,y/denom,e/denom])


def integrate(length,source):
    t,g = source["T"],source["g"]
    tau = source["fine"]["matches"]["Y"]["tau"]
    delta = float(source["delta"])
    grid,w = cc(INTERVALS)
    nodes = []
    max_a = 0.
    for idx,h in enumerate(grid):
        if idx%16==0:
            print("L",length,"node",idx,flush=True)
        blocks = eigenblocks(length,delta,h)
        squared = ring_states(length,delta,h)
        rows = []
        for dt in (0.,-tau,tau):
            beta = 1/(t+dt)
            raw,_,_ = evaluate(squared,length,beta,g,h)
            terms = [slopes(blocks,length,beta,g,m) for m in TIME]
            coarse,fine = extrapolate(*terms[:3]),extrapolate(*terms[1:])
            max_a = max(max_a,abs(fine[0]))
            rows.append([*raw,dress(raw[1],coarse,length,False),
                         dress(raw[1],fine,length,False),dress(raw[1],fine,length,True)])
        nodes.append(rows)
    grid2,w2 = cc(INTERVALS//2)
    demand(np.max(abs(grid[::2]-grid2))<1.e-14,"nested field nodes")
    ref = source["fine"]
    target = np.array([[ref["center"][i] for i in (0,2)],
                       [ref["matches"]["Y"][i] for i in ("Y","U")]])
    def reduce(items,weights):
        fields = np.array(items)
        l = fields[...,0]+np.log(weights[:,None,None])
        probs = np.exp(l-logsumexp(l,axis=0))
        center,low,high = np.einsum("htm,htmo->tmo",probs,fields[...,1:])
        vals = np.stack((center,high-low),axis=1)
        return {key:dict(values=v.tolist(),relative=(v/target-1).tolist())
                for key,v in zip(RULES,vals,strict=True)}
    return dict(N=length,T=t,g=g,tau=tau,max_abs_A=float(max_a),
                reference=target.tolist(),nested=reduce(nodes[::2],w2),fine=reduce(nodes,w))


def run(source=STRONG/"worker"/"3985-joint"/"signal.json",bench=DEFAULT/"bench.json"):
    doc = verified(source)
    prior = verified(bench)
    cases = []
    for length in (6,8):
        z = next(v for v in doc["rows"] if v["N"]==length)
        demand(z["delta"]=="0.3985" and z["station"]=="joint","reference station")
        out = integrate(length,z)
        old = next(v for v in prior["cases"] if v["N"]==length)
        err = 0.
        for key in ("gaussian","static"):
            ref = old["rules"][-1]["stations"]["joint"][key]
            ratio = np.array(out["fine"][key]["values"])/np.array([ref["center"],ref["Y"]])
            err = max(err,float(np.max(abs(ratio-1.))))
        demand(err<1.e-6,"independent field quadrature check")
        out["base_quadrature_change"] = err
        cases.append(out)
        print(length,"signed errors",out["fine"]["exponential"]["relative"],flush=True)
    names = (*SOURCES,"scaleup_dyn_bench","scaleup_dyn_wick","scaleup_dyn_wick_bench")
    return dict(**provenance(names,[source,bench]),passed=True,cases=cases,time=TIME,cut=CUT,
                intervals=INTERVALS,numpy=np.__version__,scipy=scipy.__version__,
                rows=["center","Y-matched window difference"],columns=["Y","U"],
                scope="Small-ring consistency diagnostic. The approximation omits O(N^-2) "
                      "terms in the log weight. The reference has 30 oscillator levels.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run())
