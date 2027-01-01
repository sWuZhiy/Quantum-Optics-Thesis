"""Finite-size turnover at a fixed, rounded normal-phase point.

Use a free (undressed) Fourier proposal for the nonlinear check. Evaluate
the spin matrices directly at each requested field without a longitudinal
or transverse field interpolant. The separate Gaussian sweep uses a finer
static and dynamic ring hierarchy and continuous imaginary time.
"""
import argparse
import os
from functools import lru_cache
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
from scipy.linalg import eigh
from scipy.special import logsumexp

from ft_tc_crossing_spectrum import matrices,blocks,chi,require,stamp,metadata
from ft_tc_crossing_paths import (
    PATHS,basis,paths,trace_ratio,quadrature,ratio_two,two_correction,spatial
)
from ft_tc_crossing_pilot import ritz

D=.04482
G=.427
NAMES=(*PATHS,"crossing_fixed")
KSEED=927410
TS=(.16,.214)
NS=np.unique(np.r_[np.arange(100,301),np.arange(310,701,10),np.arange(701,811),
                   np.arange(820,1001,10),np.arange(1050,2001,50),
                   [2500,3000,4000,6000,8000,12000,16000,24000,32000,48000,65536,131072]])
# Spatial lengths, scramble size and quadrature vary independently across groups.
CASES=(
    ((237,0),(238,0)),
    ((239,0),(240,0),(236,0)),
    ((150,0),(350,0),(1000,0)),
    ((150,1),(350,1),(1000,1)),
    ((700,0),(750,0),(800,0)),
    ((2000,0),(8000,0),(32000,0)),
    ((2000,1),(8000,1),(32000,1)),
    ((237,0),(238,0)),
    ((350,0),(750,0),(1000,0)),
    ((750,1),(237,1),(238,1)),
)
MESH=(24,48,96)
SWEEP=((96,10,9),(144,11,10))


def config(task):
    if task<2:return 8,12,8,48
    if task in (7,8):return 7,12,8,68
    if task in (5,6):return 7,6,6,96
    return 8,8,6,52


def grid(k):
    x,w=np.polynomial.legendre.leggauss(k)
    return .6*(x+1),w


def origin(T,l):
    u=.5*D/T
    v=np.sqrt(np.sinh(u)**2+np.exp(-.8/T))
    a,b=np.cosh(u)+v,np.cosh(u)-v
    return l*(.2/T+np.log(a))+np.log1p((b/a)**l)


def integrated(n,h,weights,var):
    a=weights@(h*h+var/n)
    b=weights@(h**4+6*h*h*var/n+3*var*var/(n*n))
    return np.array([a*n/(4*G**2),b*(n/(4*G**2))**2,1-b/(3*a*a)])


def deterministic(k,last,dyn,progress):
    # Energies give the static spin trace. Kubo kernel on the longest two rings.
    h,w=grid(k)
    logs,resp={},{}
    modes=96
    for l in range(last-7,last+1):
        sec=matrices(l,D)
        e0=blocks(sec,0.,True)
        for t in TS:
            require(abs(np.log(sum(m*np.exp(-e/t).sum() for m,e,_ in e0))-origin(t,l))
                    <2e-11,"zero-field transfer")
        spec=[]
        res=[]
        for j,x in enumerate(h):
            state=blocks(sec,x,l<dyn-1 or l>dyn)
            spec.append([np.log(sum(m*np.exp(-e/t).sum() for m,e,_ in state)) for t in TS])
            if dyn-1<=l<=dyn:
                res.append(chi(state,l,1/np.array(TS),modes=modes))
            progress(f"L{l} {j+1}/{k}")
        logs[l]=np.array(spec).T
        if res:resp[l]=np.array(res).transpose(1,0,2)[:,:,:modes]
    records=[]
    for s,T in enumerate(TS):
        q={l:r[s] for l,r in logs.items()}
        delta=q[dyn-1]-(1-1/dyn)*q[dyn]
        rho=ratio_two(delta,dyn)
        omega=2*np.pi*T*np.arange(1,modes+1)
        free=8*G*G/(1+omega**2)
        zero=8*G*G*(.5/np.tanh(.5/T)-T)
        rec=[]
        for n0 in NS:
            n=int(n0)
            lo,hi,_=ritz(q,n,last,4)
            f=-h*h/(16*G*G*T)
            factor=-rho*(1+rho**(dyn-1))*(1-rho**(n-dyn))/((1-rho)*(1+rho**n))
            kern=resp[dyn][s]+factor[:,None]*(resp[dyn-1][s]-resp[dyn][s])
            u=kern*free
            require(u.min()>-1.e-7 and u.max()<.6,"nonzero Matsubara modes")
            label=-np.log1p(-u).sum(axis=1)
            var=zero+2*T*np.sum(free*u/(1-u),axis=1)
            entries=[]
            for p,dress,v in ((lo,0,0.),(lo,0,zero),(lo,label,var),(hi,label,var)):
                weights=n*(f+p)+dress+np.log(w)
                weights=np.exp(weights-logsumexp(weights))
                entries.append(integrated(n,h,weights,v))
            rec.append(entries)
        records.append(rec)
    return dict(n=NS,T=np.array(TS),estimates=np.array(records),h=h)


@lru_cache(None)
def sector(l):
    sec=matrices(l,D)
    return [(m,x,v,*eigh(v,driver="evd")) for m,x,v in sec]


def prepare(l,T,h,m):
    # Fixed eigenvectors of X outside the field/temperature loop.
    z=0.
    vals=[]
    v=np.arange(1,m//2+1)
    trig=2-2*np.cos(2*np.pi*v/m)
    freq=np.zeros(m//2)
    for mult,x,V,a,w in sector(l):
        e,b=eigh(np.diag(x)+h*V,driver="evd")
        pop=np.exp(-e/T)
        z+=mult*pop.sum()
        u=b.T@w
        step=(u.T*np.exp(-e/(m*T)))@u
        vals.append((mult,step,np.rint(2*a)*.5))
        i,j=np.triu_indices(len(e),1)
        op=b.T@V@b
        q=np.exp((e[i]-e[j])/(m*T))
        c=mult*op[i,j]**2*(pop[i]-pop[j])*(1-q*q)
        freq+=(c/((1-q)**2+q*trig[:,None])).sum(axis=1)
    freq/=T*m*l*z
    return np.log(z),freq[basis(m)[1]-1],[(d/z,b,a) for d,b,a in vals]


def corrected(n,h,T,m,L,draw):
    a=prepare(L-1,T,h,m)
    b=prepare(L,T,h,m)
    diff,baseline,kernel=spatial(a,b,n,L)
    p=b[0]/L+baseline-h*h/(16*G*G*T)
    vectors,js=basis(m)
    free=8*G*G/(1+(2*m*T*np.sin(np.pi*js/m))**2)
    q=kernel*free
    require(q.min()>-1e-7 and q.max()<.6,"free reweight")
    base=np.exp(-.5*np.log1p(-q).sum())*quadrature(n,h,T*(free/(1-q)).sum())
    op=np.sqrt(m*T*free/n)[:,None]*vectors
    pts=draw.reshape(-1,m-1)
    res=np.empty((len(pts),3))
    diagnostic=np.zeros(4)
    for start in range(0,len(pts),64):
        part=pts[start:start+64]
        noise=part@op
        x=np.vstack([noise,-noise])
        f=np.log(trace_ratio(a[2],T,x))
        g=np.log(trace_ratio(b[2],T,x))
        d=diff+f-(1-1/L)*g
        logf=n*(g/L+two_correction(ratio_two(d,L),n,L)-baseline)
        quad=.5*(part*part)@q
        delta=logf-np.tile(quad,2)
        sq=(h+x)**2
        moments=np.column_stack([np.ones(len(x)),sq.mean(axis=1),(sq*sq).mean(axis=1)])
        # Under the bare proposal, analytic Gaussian contraction is known.
        raw=moments*np.expm1(delta)[:,None]
        res[start:start+len(part)]=raw.reshape(2,len(part),3).mean(axis=0)*np.exp(quad[:,None])
        diagnostic=np.maximum(diagnostic,[max(0.,-min(d)),max(0.,max(d)-np.log(2)/L),
                                           np.max(abs(delta)),max(quad)])
    reps=res.reshape(*draw.shape[:2],3)
    return p,base,reps.mean(axis=1),reps[:,:draw.shape[1]//2].mean(axis=1),diagnostic

def finite(n,T,m,L,k,reps,power,seed,progress):
    h,w=grid(k)
    draw=paths(m,reps,power,seed)
    vals=[]
    idx=[]
    for i,u in enumerate(h):
        # Compare the direct pressure with the analytic value at the origin
        # to truncate tiny centroid weights before tracing a time sequence.
        b=blocks(matrices_cache(L),u,True)
        q=np.log(sum(mul*np.exp(-e/T).sum() for mul,e,_ in b))
        logw=n*((q-origin(T,L))/L-u*u/(16*G*G*T))
        if logw<-42:continue
        vals.append(corrected(n,u,T,m,L,draw))
        idx.append(i)
        progress(i+1)
    p,a,b,c,d=(np.array(v) for v in zip(*vals))
    A=n*p+np.log(w[idx])
    weight=np.exp(A-logsumexp(A))
    return dict(base=weight@a,full=np.einsum("i,ijk->jk",weight,b),
                half=np.einsum("i,ijk->jk",weight,c),flags=d.max(axis=0),
                h=h[idx],weight=weight)


@lru_cache(None)
def matrices_cache(l):
    return matrices(l,D)


def analyse(data,n):
    def norm(x):
        z,a,b=np.moveaxis(x,-1,0)
        return np.stack([a/z*n/(4*G*G),b/z*(n/(4*G*G))**2,1-b*z/(3*a*a)],axis=-1)
    base=data["base"]
    out=[norm(base)]
    for tag in ("full","half"):
        r=data[tag]
        val=norm(base+r.mean(axis=0))
        jack=norm(base+(r.sum(axis=0)-r)/(len(r)-1))
        out.extend([val,jack.std(axis=0)*np.sqrt(len(r)-1)])
    return out


def job(root,j):
    out=root/str(j)
    out.mkdir(exist_ok=False,parents=True)
    def note(message):
        (out/"status.txt").write_text(str(message),encoding="ascii")
    def meta(**kw):
        v=metadata(NAMES)
        v.update(delta=D,g=G,**kw)
        return v
    note("start")
    if j>=len(CASES):
        k,l,r=SWEEP[j-len(CASES)]
        record=meta(k=k,L=l,dynamic=r)
        data=deterministic(k,l,r,note)
        stamp(out,record,**data)
    else:
        L,reps,power,k=config(j)
        for i,(n,s) in enumerate(CASES[j]):
            for m in MESH:
                def mark(r):
                    note(f"{i+1}/{len(CASES[j])} N{n} m{m} h{r}/{k}")
                seed=KSEED+2000*j+m
                mark(0)
                record=meta(k=k,L=L,seed=seed,n=n,T=TS[s],reps=reps,power=power,slices=m)
                data=finite(n,TS[s],m,L,k,reps,power,seed,mark)
                path=out/(str(i)+"_"+str(m))
                path.mkdir()
                stamp(path,record,**data)
    note("complete")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--id",type=int,required=True,choices=range(len(CASES)+len(SWEEP)))
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    job(args.output,args.id)
