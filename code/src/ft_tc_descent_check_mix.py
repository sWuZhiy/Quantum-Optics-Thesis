"""Integrate the full spin-trajectory diagnostic over the cavity centroid.

Only a total-variation *diagnostic* after quadrature and scrambled Sobol sampling.
No replacement of the thermal spin product by a Taylor polynomial in the weights.
"""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from scipy.special import ndtr,softmax
from scipy.integrate import cumulative_trapezoid
from ft_tc_descent_bias_profiles import unpack
from ft_tc_descent_check import (CODE,BASE,OUTPUT,verified,demand,provenance,write,
                                 draw,bridge,sample,summarize)

MODULES = (*CODE,"descent_check_mix")
SEED = 4280701
FILES = [OUTPUT/(k+".json") for k in ("profiles","late","readout","small")]


def centroid(r,n,k,mesh=16384):
    """Mid-quantiles under the full static potential instead of a well expansion."""
    p,_ = unpack(r)
    grid = np.linspace(0.,.4,mesh+1)
    x = grid*grid
    slope = (r["m"]-p(x))*n*x/r["T"]
    demand(min(slope)>-1.e-8 and slope[-1]>35,"static pressure")
    cdf = cumulative_trapezoid(np.exp(-slope),grid,initial=0.)
    return np.interp((np.arange(k)+.5)*cdf[-1]/k,cdf,grid)


def normal_tv(ratio):
    """TV of two centered real Gaussians given the ratio of variances."""
    x = np.maximum(ratio,1/ratio)
    r = np.ones_like(x)
    valid = (x>1.)
    r[valid] = np.sqrt(np.log(x[valid])/(x[valid]-1))
    return 2*(ndtr(r*np.sqrt(x))-ndtr(r))


def continuum(coeff,h,n):
    """Continuous Gaussian model and size of retained Hermite perturbations."""
    ell,v,a,b,c,d,e = np.array([f(h*h) for f in coeff])
    weight = softmax(ell)
    norm = np.sqrt((a*a+2*b*b+24*d*d+720*e*e)/n**2+6*(h*c)**2/n)
    drift = weight@a/n
    change = (weight@norm+abs(drift))/(2*(1+drift))
    return weight,v,change


def summarize_grid(ell,v,h,coeff,n,absolute,signed):
    w = softmax(ell)
    p,u,hermite = continuum(coeff,h,n)
    mixing = .5*abs(w-p).sum()
    blur = np.minimum(p,w)@normal_tv(v/u)
    def measure(y):
        return dict(mean=float(np.mean(y)),se=float(np.std(y,ddof=1)/np.sqrt(len(y))))
    raw = w@absolute
    norm = w@signed
    # Exact TV inequality if integrals were exact. The computed version is
    # a quadrature estimate, not a certified upper confidence limit.
    proxy = (raw+abs(norm))/(2*(1+norm))
    return dict(weight=mixing,variance=blur,hermite=hermite,absolute=measure(raw),
                mass=measure(norm),tv=measure(proxy),combined=np.mean(proxy)+mixing+blur+hermite)


def simulate(row,n,l,m,points,reps,power,seed):
    d,t,g = row["delta"],row["T"],row["g"]
    _,coeff = unpack(row)
    h = centroid(row,n,points)
    u = centroid(row,n,points,8192)
    normals = [draw(m,power,seed+j) for j in range(reps)]
    vals,meta = [],[]
    for i,y in enumerate(h):
        state = bridge(l,d,t,g,y,m)
        values,_ = sample(state,1/t,n,l,np.vstack(normals))
        vals.append(values.reshape(2,reps,-1).transpose(1,0,2))
        meta.append(dict(h=float(y),**state[-1]))
    vals = np.array(vals)
    ell,v = [np.array([r[k] for r in meta]) for k in ("ell","variance")]
    def report(x):
        return summarize_grid(ell,v,h,coeff,n,abs(x).mean(axis=(2,3)),x.mean(axis=(2,3)))
    for r,values in zip(meta,vals):
        r["absolute"] = abs(values).mean(axis=(1,2)).tolist()
        r["signed"] = values.mean(axis=(1,2)).tolist()
    return dict(delta=d,T=t,N=n,g=g,L=l,M=m,centroids=points,reps=reps,power=power,
                seed0=seed,maximum=float(np.max(abs(vals))),half=report(vals[:,:,:,:1<<(power-1)]),
                full=report(vals),nodes=meta,inverse_mesh=float(np.max(abs(h-u))))


def settings():
    # d,t,n,radius comes from previous window diagnostics, without changing the fit.
    a,b,c,e = map(verified,FILES)
    for doc in (c,e):
        for item in doc["records"]:
            d,t = item["delta"],item["T"]
            row = next(v for v in a["records"]+b["records"]
                       if v["delta"]==d and v["T"]==t and v["L"]==12)
            if doc is c:
                n,others = (8000000 if d==.39 else 2000000),item["compare"]
            elif t in (.12,.165):
                n,others = 850000,item["checks"]
            else:
                continue
            guard = next(v for v in others if v["N"]==n)["gain"][-1]
            demand(guard["gain"]==.001,"gain")
            for value in (n,2*n):
                yield row,value,guard["robust_radius"]/2


def run():
    rows = []
    for row,n,budget in settings():
        controls = [(4,64,8,8,5),(4,128,12,8,6),(6,32,8,8,5)]
        if row["T"]==.12 and n==850000:
            controls += [(4,256,12,8,6),(4,128,24,8,6),(6,64,8,8,5)]
        for l,m,k,r,p in controls:
            val = simulate(row,n,l,m,k,r,p,SEED)
            print(val["delta"],val["T"],n,l,m,val["full"]["combined"],budget,flush=True)
            rows.append(dict(**val,budget=budget))
    return dict(**provenance(MODULES,FILES),passed=True,threads=1,
                seed_start=SEED,numpy=np.__version__,scipy=scipy.__version__,
                records=rows,scope="Numerical total variation diagnostic, shared paths across "
                "centroids and settings. Static fit and finite mesh errors not certified.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
