"""Repeat the synthetic thermal protocol with finite independent samples."""
import argparse
from pathlib import Path

import numpy as np
import scipy
from scipy.special import roots_legendre

from ft_tc_deep_static import BLUR, MODULES, grid, load_models
from ft_tc_deep_static_fit import inverse, recover
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified

SEED = 270101
REPEATS = 128
CASES = ((2,4096,0.),(8,256,0.),(8,4096,0.),(16,4096,0.),(16,4096,BLUR))


def law(m,t,n,jitter):
    if not jitter:
        _,p,v = m.observations(t,n)
        return p,v
    x,w = roots_legendre(32)
    p = 0.
    for a,b in zip(x,w):
        _,pk,v = m.observations(t+jitter*a,n)
        p += .5*b*pk
    return p,v


def draws(rng,p,v,reps,shots):
    # Put a modal category last. NumPy assigns it the residual probability.
    order = (np.arange(1,len(v)+1)+np.argmax(p,axis=1)[:,None])%len(v)
    probs = np.take_along_axis(p,order,axis=1)
    vals = v[order]
    demand(np.max(abs(p.sum(axis=1)-1))<1.e-12 and np.min(p)>=0,"sampling law")
    for j in range(0,reps,8):
        counts = rng.multinomial(shots,probs,size=(min(8,reps-j),len(p)))
        yield from np.sum(counts*vals,axis=-1)/shots


def trial(m,n,shots,jitter,rng,repeats):
    t = grid(m.t,n)
    p,v = law(m,t,n,jitter)
    keys = ("unmodeled","calibrated") if jitter else ("step","sextic")
    estimates = {k:np.full((repeats,2),np.nan) for k in keys}
    for i,y in enumerate(draws(rng,p,v,repeats,shots)):
        # The same realization is given to both estimators.
        try:
            f = recover(t,y,n)
        except ValueError:
            f = None
        if f:
            estimates[keys[0]][i] = (f["P_corrected"],f["Q_corrected"])
        try:
            if jitter:
                c = recover(t,y,n,jitter=jitter)
                estimates["calibrated"][i] = (c["P_corrected"],c["Q_corrected"])
            elif f:
                c = inverse(t,y,n,f)
                estimates["sextic"][i] = (c["P"],c["Q"])
        except ValueError:
            # Rejections count against the joint success rates.
            pass
    return estimates


def summarize(sample,targets):
    """sample[r,i,j] is observable j at station i in repetition r."""
    ok = np.isfinite(sample).all(axis=(1,2))
    rel = abs(sample/targets-1)
    joint = (sample[:,0,0]>sample[:,1,0])&(sample[:,1,1]>sample[:,0,1])&ok
    def count(t):
        return int(np.sum(t))
    results = dict(rejections=count(~ok),correct_rankings=count(joint),
                   all_within_two_percent=count(np.amax(rel,axis=(1,2))<.02))
    for j,key in enumerate(("P","Q")):
        worst = rel[:,:,j].max(axis=1)
        results[key] = dict(both_within_two_percent=count(worst<.02),
            median_and_95th=np.quantile(worst[ok],[.5,.95]).tolist() if ok.any() else None)
    return results


def run(folder,static):
    files,models,_ = load_models(folder)
    base = verified(static)
    demand(base["passed"] and base["jitter_half_width"]==BLUR and
           all(base["labels"][k]["reference"]==m.exact for k,m in models.items()),
           "scan settings")
    meta = provenance((*MODULES,"deep_static_shots"),files+[static])
    meta["seed"] = SEED
    rng = np.random.default_rng(SEED)
    cases = []
    for size,shots,jitter in CASES:
        n = size*10**12
        row = dict(N=n,shots_per_T=shots,jitter=jitter,
                   readings_per_station=shots*len(grid(.125,n)),fields=[])
        for ids in (("s1","s2"),("s3","s4")):
            samples = [trial(models[k],n,shots,jitter,rng,REPEATS) for k in ids]
            targets = np.array([[models[k].p,models[k].q] for k in ids])
            methods = {key:summarize(np.stack([s[key] for s in samples],axis=1),targets)
                       for key in samples[0]}
            row["fields"].append(dict(ids=ids,**methods))
        cases.append(row)
        print(n,shots,jitter,flush=True)
    return dict(**meta,passed=True,numpy=np.__version__,scipy=scipy.__version__,
                repetitions=REPEATS,scope="Static independent synthetic samples only.",
                cases=cases)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",required=True,type=Path)
    cli.add_argument("--output",required=True,type=Path)
    opt = cli.parse_args()
    if opt.output.exists():
        raise FileExistsError(opt.output)
    write(opt.output,run(opt.input.resolve(),opt.output.resolve().with_name("static.json")))
