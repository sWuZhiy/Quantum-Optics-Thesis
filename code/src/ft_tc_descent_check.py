"""All-orders spin propagator on a non-static path, with cancellation-safe traces.

The quadratic response is a sampling proposal only. Even/odd residuals
propagate both signs of the *full* matrix product, with no cumulant cutoff.
"""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from ft_tc_scaleup_dyn_bridge import (basis,draw,transfer,ratios,eigenblocks,
                                     SOURCES,verified,demand,provenance,write)
from ft_tc_descent_bias import kernels,hermite,gaussian
from ft_tc_descent_bias_profiles import OUTPUT
from ft_tc_descent_bias_profiles import CODE as SOURCE2
from ft_tc_scaleup_dyn import ring_states,spectral_table
from ft_tc_return_size_modes import fluctuation

CODE = tuple(dict.fromkeys((*SOURCES,*SOURCE2,"scaleup_dyn_bridge","descent_check")))
BASE = OUTPUT.parent/"check"
SEED = 17430001


def even_odd(rows,beta,fields):
    """Return traces Z2, Z3+ odd and Z4+ even relative to the static trace."""
    samples,m = fields.shape
    out = np.zeros((3,samples))
    norm = 0.
    for weight,k,force in rows:
        if not np.any(force):
            norm += weight*np.trace(np.linalg.matrix_power(k,m))
            continue
        n = len(force)
        z = np.eye(n)
        u,v,a,b = np.zeros((4,samples,n,n))
        t = ((-beta/m)*fields[:,:,None]*force[None,None,:]).transpose(1,0,2)
        sh = np.sinh(t)
        sh1 = 2*np.sinh(t/2)
        cm1 = .5*sh1*sh1
        # cosh(t)-1-t^2/2, factored before differencing.
        cm2 = .5*(sh1-t)*(sh1+t)
        sm1 = sh-t
        for p in range(m):
            z = z@k
            u = u@k
            v = v@k
            b = b@k
            a = a@k
            def shift(j):
                return j[p][:,None,:]
            # u,v are first and second degree, a,b carry all remaining powers.
            e = shift(t)
            c,d = shift(cm1),shift(sh)
            a,b = (a*(1+c)+(v+b)*d+u*c+z*shift(sm1),
                   b*(1+c)+a*d+v*c+u*shift(sm1)+z*shift(cm2))
            v += (u+.5*z*e)*e
            u += z*e
        norm += weight*np.trace(z)
        for o,r in zip(out,(v,a,b)):
            o += weight*np.trace(r,axis1=1,axis2=2)
    demand(abs(norm-1)<1e-10,"normalization drift")
    return out/norm


def residual(rows,beta,fields,n,length):
    """Return r_+,r_- with exact density/proposal=1+r at fixed discretization."""
    q,odd,even = even_odd(rows,beta,fields)
    shift = even+np.array([odd,-odd])
    excess = q+shift
    demand(np.min(excess)>-1.e-10,"Jensen")
    value = np.expm1((n/length)*(shift+(np.log1p(excess)-excess)))
    return value,(n/length)*q


def bridge(length,delta,t,g,h,m,wick=False):
    b = 1/t
    blocks = eigenblocks(length,delta,h)
    if wick:
        ker = kernels(blocks,b,m)
        f2 = ker[0]
    else:
        f2 = response(blocks,b,m)
    ell,c,gap = gaussian(f2,length,b,g)
    rows = transfer(blocks,b,m)
    harmonics,k = basis(m)
    freq = (2*m/b)*np.sin(np.pi*k/m)
    free = (m/b)*8*g*g/(1+freq**2)
    force = np.sqrt(c[k])[:,None]*harmonics
    cost = .5*(c[k]/free-1.)
    result = dict(ell=ell,gap=gap,variance=float(c.sum()/(m*(4*g)**2)))
    if wick:
        result.update(wick=hermite(ker,length,b,c).tolist())
    return rows,force,cost,result


def response(blocks,beta,m):
    """Two-point response, no higher-order data in the proposal."""
    start = min(e[0] for _,e,_ in blocks)
    z = sum(mult*np.exp(-beta*(e-start)).sum() for mult,e,v in blocks)
    mean = sum(mult*np.exp(-beta*(e-start))@v.diagonal() for mult,e,v in blocks)/z
    ans = np.zeros(m)
    for mult,e,v in blocks:
        w = ((v+v.T)*.5-mean*np.eye(len(e)))**2
        p = np.exp((-beta/m)*np.arange(m+1)[:,None]*(e-start)[None,:])
        ans += (mult/z)*np.sum((p[:-1]@w)*p[:0:-1],axis=1)
    return ans


def sample(state,beta,n,length,points,chunk=128,direct=False):
    rows,force,cost,_ = state
    out,errors = [],[]
    for j in range(0,len(points),chunk):
        z = points[j:j+chunk]
        fields = (z@force)/np.sqrt(n)
        values,q = residual(rows,beta,fields,n,length)
        err = np.max(abs(q-(z*z)@cost))
        demand(err<1e-9,"proposal mismatch")
        if direct:
            raw = ratios(rows,beta,np.vstack((fields,-fields))).reshape(2,-1)
            check = np.expm1((n/length)*np.log(raw)-q)
            errors.append(float(np.max(abs(check-values))))
        out.append(values)
    return np.hstack(out),max(errors,default=0.)


def summarize(vals):
    # vals has shape (replicates,signs,draws). The sign pair shares a path.
    def col(v):
        return dict(mean=float(np.mean(v)),se=float(np.std(v,ddof=1)/np.sqrt(len(v))))
    even = np.mean(vals,axis=(1,2))
    abs_mean = np.mean(abs(vals),axis=(1,2))
    return dict(even=col(even),absolute=col(abs_mean),
                maximum=float(np.max(abs(vals))),rms=col(np.sqrt(np.mean(vals**2,axis=(1,2)))))


def trial(length,d,t,g,h,m,n,reps,power,seed):
    state = bridge(length,d,t,g,h,m,wick=True)
    _,_,_,info = state
    exact = fluctuation(spectral_table(ring_states(length,d,h),length,1/t),t,g,48)
    estimates = []
    for i in range(reps):
        z = draw(m,power,seed+i)
        val,diff = sample(state,1/t,n,length,z,direct=i==0)
        if i==0:
            check = diff
        estimates.append(val)
    y = np.array(estimates)
    full,half = summarize(y),summarize(y[:,:,:1<<(power-1)])
    return dict(**info,L=length,delta=d,T=t,g=g,h=h,M=m,N=n,reps=reps,power=power,
                expected_weight=info["wick"][0]/n,continuous=exact.tolist(),
                direct_check=check,half=half,full=full,seed0=seed)


def run():
    f = OUTPUT/"profiles.json"
    row = next(v for v in verified(f)["records"]
               if v["delta"]==.38 and v["T"]==.12 and v["L"]==12)
    records = []
    for l,m,p in ((4,16,9),(4,32,9),(4,64,9),(4,128,9),(6,32,8),(6,64,8),(8,32,6)):
        v = trial(l,.38,.12,row["g"],np.sqrt(row["x"]),m,850000,8,p,SEED)
        demand(v["gap"]>.4 and v["direct_check"]<1.e-7,"direct verification")
        print(l,m,v["full"]["absolute"],v["full"]["even"],v["expected_weight"],flush=True)
        records.append(v)
    return dict(**provenance(CODE,[f]),passed=True,threads=1,seed_start=SEED,records=records,
                numpy=np.__version__,scipy=scipy.__version__,
                scope="All orders of the time product at fixed auxiliary ring and time mesh.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
