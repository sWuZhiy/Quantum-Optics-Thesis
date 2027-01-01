"""Full (non-Gaussian) imaginary-time spin traces at a prescribed centroid.

Antithetic scrambled Sobol samples, common paths across spatial extrapolants.
The exactly integrated Gaussian term is used as a control variate.  This is
an independent numerical check, not a rigorous spin-length or mesh bound.
"""
import argparse
import os
from pathlib import Path
from functools import lru_cache

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
from scipy.linalg import eigh
from scipy.special import ndtri
from scipy.stats import qmc
from ft_tc_crossing_spectrum import blocks,matrices,stamp,require,G,TC,THERMAL,metadata,sha
from ft_tc_crossing_pilot import (
    PILOT,spectrum,log_traces,fields,panels,static,ratio_two,two_correction,MC,T_of
)

PATHS=(*PILOT,"crossing_paths")
SEED=578106


@lru_cache(maxsize=10)
def spin(n):
    return matrices(n)


@lru_cache(maxsize=6)
def basis(m):
    """Unit-norm real Fourier vectors with the centroid projected out."""
    i=np.arange(m)
    b=[]
    for j in range(1,m//2):
        a=2*np.pi*j*i/m
        b.extend((np.sqrt(2/m)*np.cos(a),np.sqrt(2/m)*np.sin(a)))
    b.append((-1.)**i/np.sqrt(m))
    freq=np.repeat(np.arange(1,m//2+1),2)[:-1]
    return np.array(b),freq


def gaussian(chi,T,m):
    _,j=basis(m)
    free=8*G*G/(1+(2*m*T*np.sin(np.pi*j/m))**2)
    q=chi*free
    require(q.max()<.9 and q.min()>-1e-6,"nonzero mode")
    cov=free/(1-q)
    return -.5*np.log1p(-q).sum(),cov,float(cov.sum()*T),q


def prepare(n,T,h,m):
    """Exact spin step at h, time-local coupling diagonal in the X basis."""
    beta=1/T
    sector=blocks(spin(n),h)
    emin=min(e[0] for _,e,_ in sector)
    z=sum(d*np.exp(-beta*(e-emin)).sum() for d,e,_ in sector)
    shifts,k=basis(m)
    sin2=4*np.sin(np.pi*np.arange(1,m//2+1)/m)**2
    chi=np.zeros(len(sin2))
    rows=[]
    for d,e,v in sector:
        levels,u=eigh(v,driver="evd",check_finite=False)
        step=(u.T*np.exp(-beta*(e-emin)/m))@u
        require(abs(2*levels-np.rint(2*levels)).max()<1e-9,"Sx levels")
        rows.append((d/z,step,.5*np.rint(2*levels)))
        # Matsubara sum of the time-step Kubo kernel for a pair e_i < e_j.
        i,j=np.triu_indices(len(e),1)
        p=np.exp(-beta*(e-emin))
        delta=beta*(e[i]-e[j])/m
        weight=d*(p[i]-p[j])*v[i,j]**2*(-np.expm1(2*delta))
        den=(np.expm1(delta))**2+np.exp(delta)*sin2[:,None]
        chi+=(weight/den).sum(axis=1)
    chi*=beta/(n*m*z)
    return np.log(z)-beta*emin,chi[k-1],rows


def trace_ratio(rows,T,eta):
    size,m=eta.shape
    out=np.zeros(size)
    for w,k,v in rows:
        p=np.exp((-1/(m*T))*eta[:,:,None]*v)
        u=k*p[:,0,None,:]
        for j in range(1,m):
            u=(u@k)*p[:,j,None,:]
        out+=w*np.trace(u,axis1=1,axis2=2)
    require(min(out)>0 and np.all(np.isfinite(out)),"positive trace")
    return out


def paths(m,reps,power,seed=SEED):
    shape=[]
    for i in range(reps):
        points=qmc.Sobol(m-1,scramble=True,seed=seed+i).random_base2(power)
        require(points.min()>0 and points.max()<1,"Gaussian transform")
        shape.append(ndtri(points))
    return np.array(shape)


def spatial(u,v,n,L):
    # Infer rho=lambda_2/lambda_1 and the susceptibility correcting length L.
    diff=u[0]-(1-1/L)*v[0]
    require(-2e-12<diff<np.log(2)/L,"static ratio")
    r=ratio_two(diff,L)
    z=-r*(1-r**(n-L))*(1+r**(L-1))/((1-r)*(1+r**n))
    return diff,two_correction(r,n,L),v[1]+z*(u[1]-v[1])


def quadrature(n,h,var):
    x=h*h
    return np.array([1.,x+var/n,x*x+6*x*var/n+3*(var/n)**2])


def corrections(n,T,h,m,rings,draw,chunk=64):
    """All-orders reweighting relative to each interpolated quadratic action."""
    direct=rings==(n,)
    candidates=[(n,"full")] if direct else [(j,"pair") for j in rings[1:]]+[
                                                  (rings[-1],"raw")]
    pre={l:prepare(l,T,h,m) for l in rings}
    fits={(l,label):spatial(pre[l-1],pre[l],n,l) if label=="pair" else
          (0.,0.,pre[l][1]) for l,label in candidates}
    key=candidates[0] if direct else candidates[-2]
    ell,cov,sigma,q=gaussian(fits[key][2],T,m)
    transform=np.sqrt(cov*m*T/n)[:,None]*basis(m)[0]
    penalty=.5*q/(1-q)
    stats=[gaussian(fits[label][2],T,m) for label in candidates]
    gauss=np.stack([np.exp(g)*quadrature(n,h,V) for g,c,V,q1 in stats])
    samples=draw.reshape(-1,m-1)
    adj=np.empty((len(candidates),len(samples),3))
    diagnostics=np.zeros((len(candidates),4))
    for start in range(0,len(samples),chunk):
        ps=samples[start:start+chunk]
        K=len(ps)
        eta=ps@transform
        eta=np.concatenate((eta,-eta))
        x=(h+eta)**2
        obs=np.stack((np.ones(2*K),x.mean(axis=1),(x*x).mean(axis=1)),axis=1)
        spent=(ps*ps)@penalty
        tables={l:np.log(trace_ratio(pre[l][2],T,eta)) for l in rings}
        for i,c in enumerate(candidates):
            l,label=c
            diff,zero,_=fits[c]
            logf=tables[l]/l
            if label=="pair":
                shifted=diff+tables[l-1]-(1-1/l)*tables[l]
                logf=logf+two_correction(ratio_two(shifted,l),n,l)-zero
                diagnostics[i,:2]=np.maximum(diagnostics[i,:2],
                              [max(0.,-shifted.min()),max(0.,shifted.max()-np.log(2)/l)])
            cost=(ps*ps)@(.5*(cov/stats[i][1]-1))
            delta=n*logf-np.tile(spent-cost,2)
            diagnostics[i,2:]=np.maximum(diagnostics[i,2:],[abs(delta).max(),max(abs(cost))])
            # Subtract the entire quadratic integrand under the SAME proposal.
            change=np.expm1(delta).reshape(2,-1)*np.exp(ell-cost)
            adj[i,start:start+K]=.5*np.einsum("ab,abj->bj",change,obs.reshape(2,K,3))
    sz=draw.shape[1]
    paired=adj.reshape(len(candidates),len(draw),sz,3)
    small=paired[:,:,:sz//2].mean(axis=2)
    return gauss,paired.mean(axis=2),small,diagnostics


def centroid_grid(n,T,k):
    end={4:3.0,6:2.5,8:2.25}.get(n,1.5)
    x,w=np.polynomial.legendre.leggauss(k)
    return end*(1+x)/2,end*w/2


def stationary(n,T,table,h):
    if n<=8:
        f=[]
        for a in h:
            sec=blocks(spin(n),a,True)
            ref=min(e[0] for d,e,_ in sec)
            f.append(np.log(sum(d*np.exp((ref-e)/T).sum() for d,e,_ in sec))-ref/T)
        press=np.array(f)/n
    else:
        logs=log_traces(table,1/T)
        f,_=static(logs,n)
        press=panels(f,h)
    l=n*(press-MC*h*h/T)
    return l-max(l)


def run(n,T,table,m,rings,reps,power,k,seed=SEED,progress=lambda x:None):
    points=paths(m,reps,power,seed)
    h,w=centroid_grid(n,T,k)
    l=stationary(n,T,table,h)
    weights=w*np.exp(l)
    weights/=sum(weights)
    total=None
    for i,a in enumerate(h):
        if weights[i]<5.e-13: continue
        quad,full,half,diag=corrections(n,T,a,m,rings,points)
        if total is None:
            total=np.zeros_like(quad)
            delta=np.zeros_like(full)
            check=np.zeros_like(half)
            flags=np.zeros_like(diag)
        total+=weights[i]*quad
        delta+=weights[i]*full
        check+=weights[i]*half
        flags=np.maximum(flags,diag)
        progress(f"{i+1}/{k}")
    return dict(gauss=total,mean=delta,half=check,flags=flags,tail=np.array(l[-1]))


def moments(rows,n):
    z,a,b=np.moveaxis(rows,-1,0)
    return np.stack((a/z*n/(4*G*G),b/z*(n/(4*G*G))**2,1-b*z/(3*a*a)),axis=-1)


def analyse(data,n):
    base=data["gauss"]
    results=[]
    for key in ("mean","half"):
        reps=data[key]
        avg=moments(base+reps.mean(axis=1),n)
        # Linearized sample uncertainty via leave-one-scramble jackknife.
        jack=moments(base[:,None,:]+(reps.sum(axis=1,keepdims=True)-reps)/(reps.shape[1]-1),n)
        se=jack.std(axis=1)*np.sqrt(reps.shape[1]-1)
        results.extend((avg,se))
    return moments(base,n),*results

# n, temperature, largest spatial ring, scrambles, binary exponent, quadrature.
STUDY=(
    tuple((n,T,n,8,7 if n==4 else 6,44) for n in (4,6) for T in (.12,.16,TC,.25)),
    ((8,.12,8,6,6,44),(8,TC,8,6,6,44)),
    ((24,1/12,8,8,7,36),(25,1/12,8,8,7,36)),
    ((32,.09,8,8,7,44),(64,.09,8,8,7,48)),
    ((125,T_of(125,3),8,6,6,56),(216,T_of(216,3),8,6,6,56)),
    ((512,T_of(512,3),7,6,6,72),(1000,T_of(1000,3),7,6,6,80)),
    ((8,.16,8,6,6,44),(8,.25,8,6,6,44)),
    ((32,TC,8,6,6,44),(100,.1,8,6,6,52)),
)
SLICES=(16,32,64)


def jobs(job_id,root,archive):
    table,checks=spectrum(archive)
    out=root/str(job_id)
    out.mkdir(parents=True,exist_ok=False)
    marker=out/"status.txt"
    stations=STUDY[job_id]
    for index,(n,T,L,reps,power,k) in enumerate(stations):
        for m in SLICES:
            def note(s):
                marker.write_text(f"{index+1}/{len(stations)} N{n} M{m} h{s}",encoding="ascii")
            note("0")
            seed=SEED+10000*job_id+100*index+m
            cfg=metadata(PATHS)
            rings=(n,) if n==L else (L-2,L-1,L)
            cfg.update(n=n,T=T,seed=seed,rings=list(rings),slices=m,reps=reps,
                       power=power,k=k,spectrum=checks)
            sub=out/(str(index)+"_"+str(m))
            sub.mkdir()
            data=run(n,T,table,m,rings,reps,power,k,seed,note)
            require(np.all(np.isfinite(data["flags"])),"path diagnostics")
            stamp(sub,cfg,**data)
    marker.write_text("complete",encoding="ascii")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--id",type=int,required=True,choices=range(len(STUDY)))
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    jobs(args.id,args.output,args.input)
