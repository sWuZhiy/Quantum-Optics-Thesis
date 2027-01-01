"""Preselected two-temperature quadrature records, without sign priors.

One .npy per temperature: raw 4-column real currents for split.json, or
one vector of unsigned integer codes (floor of |Y|/step, saturated) for
loss.json. The acquisition assumptions in the derivation apply.
Floating point bisection is an analysis tool, not an interval certificate.
"""
import argparse
import json
from pathlib import Path

import numpy as np


def robust_mean(data,alpha,weights=None):
    """Monotone Catoni score, using log1p even in the central region."""
    x=np.asarray(data,dtype=float)
    if x.ndim!=1 or not x.size or not np.isfinite(x).all() or not 0<alpha<np.inf:
        raise ValueError("finite vector and positive tuning required")
    if weights is not None:
        weights=np.asarray(weights,dtype=float)
        if (weights.shape!=x.shape or np.any(weights<=0)
                or not np.isfinite(weights).all()):
            raise ValueError("bad histogram")
    l,h=float(x.min()),float(x.max())
    for _ in range(100):
        c=.5*l+.5*h
        if not l<c<h:break
        with np.errstate(over="raise",invalid="raise"):
            y=alpha*(x-c)
            v=np.sign(y)*np.log1p(abs(y)+.5*y*y)
            value=np.sum(v if weights is None else v*weights,dtype=np.longdouble)
        if value>0:l=c
        elif value<0:h=c
        else:return c
    if h-l>1e-12*max(1.,abs(l),abs(h)):
        raise ArithmeticError("insufficient bisection resolution")
    return .5*l+.5*h


def run_sample(values,rec,split):
    spec=rec["blind"]
    x=np.asarray(values)
    if not x.ndim or len(x)<int(spec["shots"]):
        raise ValueError("not enough independent shots for this preselected plan")
    c=float(rec["c"])
    if split:
        if x.ndim!=2 or x.shape[1]!=4 or x.dtype.kind not in "fiu":
            raise ValueError("expected four real currents per shot")
        v=x.astype(float)
        first=v[:,0]*v[:,1]
        second=v[:,2]*v[:,3]
        score=first*second-3*c*(first+second)
        pa=float(spec["pair_alpha"])
        a,b=robust_mean(first,pa),robust_mean(second,pa)
        linear=robust_mean(score,float(spec["score_alpha"]))
        estimate=linear+3*c*(a+b)-3*a*b
        eps=.499*float(rec["gap"])
        low,high=estimate-eps,estimate+eps
    else:
        if (x.ndim!=1 or x.dtype.kind not in "iu" or x.min()<0 or x.max()>65535):
            raise ValueError("expected unsigned magnitude codes in [0,65535]")
        hist=np.bincount(x.astype(np.int32))
        ids=np.flatnonzero(hist)
        w=(ids*float(rec["step"]))**2
        a=robust_mean(w,float(spec["mean_alpha"]),hist[ids])
        score=w*w-6*c*w
        linear=robust_mean(score,float(spec["score_alpha"]),hist[ids])
        estimate=linear+6*c*a-3*a*a
        low=estimate-float(rec["radius"])-float(rec["bias_up"])
        high=estimate+float(rec["radius"])+float(rec["bias_down"])
    if not np.isfinite([low,high]).all():
        raise ArithmeticError("nonfinite result")
    guard=1e-12*max(1.,abs(estimate),c*c,abs(linear))
    sign="positive" if high < -guard else ("negative" if low > guard else "unresolved")
    return dict(shots=len(x),K4_interval=[low,high],binder_sign=sign,
                target="scaled source" if split else "analog detector")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan",type=Path,required=True)
    p.add_argument("--index",type=int,required=True,help="preselected zero-based table row")
    p.add_argument("--cold",type=Path,required=True)
    p.add_argument("--hot",type=Path,required=True)
    a=p.parse_args()
    table=json.loads(a.plan.read_bytes())
    if not table["passed"] or not 0<=a.index<len(table["rows"]):
        raise ValueError("invalid plan")
    rec=table["rows"][a.index]
    if rec["combined"] is None:
        raise ValueError("no readout design certified here")
    split="ambiguity" in table
    print(json.dumps({k:run_sample(np.load(getattr(a,k),allow_pickle=False),rec[k],split)
                      for k in ("cold","hot")},indent=2))


if __name__=="__main__":
    main()
