"""Smooth pressure from positive transfer powers. Ratio, Ritz reduction and residual test."""
import argparse
from pathlib import Path
import os
if __name__=="__main__":
    for k in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS","OMP_NUM_THREADS"):
        os.environ[k]="1"

import numpy as np
from scipy.fft import dct
from numpy.polynomial import chebyshev as ch
from ft_tc_threshold_moments import CODE as PREV, OUT, MAIN, normal, demand, provenance, write, sha
from ft_tc_upper_join import verified

CODE=(*PREV,"threshold_ritz","upper_join")


def ritz(logz,n=12,k=4,penalty=3e-12):
    """Last axis gives moments 3..12. Normalize by top trace ratio, then optimize a filter."""
    u=logz[...,:n-2]
    base=u[...,-1]-u[...,-2]
    r=n-2*k
    demand(r>=3 and n<=12,"moment indices")
    m=np.exp(u[...,r-3:]-base[...,None]*np.arange(r,n+1))
    idx=np.add.outer(np.arange(k),np.arange(k))
    a,b,c=(m[...,idx+i] for i in range(3))
    # Stabilize nearly rank-deficient small Gram matrices only in the choice
    # of coefficients. Evaluate the quotient with the unregularized moments.
    def form(v,m,w):
        return np.einsum('...i,...ij,...j->...',v,m,w,optimize=False)
    chol=np.linalg.cholesky(a+penalty*np.eye(k))
    inv=np.linalg.inv(chol)
    dual=inv.swapaxes(-1,-2)
    sym=inv@b@dual
    v=(dual@np.linalg.eigh(.5*(sym+sym.swapaxes(-1,-2)))[1][...,-1:])[...,0]
    q=form(v,a,v)
    zhat=form(v,b,v)/q
    residual=form(v,c,v)/q-zhat**2
    root2=np.maximum(0,m[...,-1]-zhat**n)**(1/n)
    sep=zhat-root2
    demand(np.all(q>0) and np.all(sep>0),"positive norm and isolated leader")
    # No claim of directed rounding: negative variances expose cancellation.
    return base+np.log(zhat),residual,sep,np.linalg.norm(v,axis=-1)


def pressure(pack,n=12,k=4):
    d,x,t=pack["d"],pack["x"],pack["t"]
    logz=pack["logz"]
    lp=normal(d[:,None],t[None,:])[0]
    gain=[]
    audit=[]
    for l,u in zip(lp,logz.transpose(1,2,3,0),strict=True):
        m,res,sep,norm=ritz(u,n,k)
        demand(np.all(np.isfinite(m)),"finite pressure")
        gain.append((m-l)*t)
        audit.append((res.min(),res.max(),sep.min(),norm.max(),
                      np.max(np.maximum(0,res)/sep*t)))
    audit=np.array(audit)
    a=np.array(gain)
    zero=0.
    if x[-1]==0:
        zero=np.max(abs(a[:,-1]))
        a[:,-1]=0.
    return a,dict(n=n,k=k,neg=audit[:,0].min(),residual=audit[:,1].max(),
            separation=audit[:,2].min(),condition=audit[:,3].max(),
            comparison=audit[:,4].max(),zero=zero)


def transform(v,axis):
    v=dct(v,type=1,axis=axis)/(v.shape[axis]-1)
    z=v.swapaxes(axis,0)
    z[[0,-1]]*=.5
    return v


def coeff(values):
    for j in range(values.ndim):
        values=transform(values,j)
    return values


def line(c,p,j):
    return ch.chebval(p,np.moveaxis(c,j,0))


def excess(p,xmax):
    # Subtract the exact endpoint before division by x.
    p=p.copy()
    p[0]-=ch.chebval(-1,p)
    f,r=ch.chebdiv(p, [.5*xmax,.5*xmax])
    demand(abs(r[0])<1e-11,"zero endpoint")
    return f


def point(c,d,t,grid):
    (_,dl,dh),(_,xl,xh),(_,tl,th)=grid
    demand(dl<=d<=dh and tl<=t<=th and xl==0,"range")
    col=line(c, (2*d-dl-dh)/(dh-dl),0)
    raw=(2*t-tl-th)/(th-tl)
    a=excess(line(col,raw,1),xh)
    dt=excess(line(ch.chebder(col,axis=1,scl=2/(th-tl)),raw,1),xh)
    ip=ch.Chebyshev(a,domain=[0.,xh])
    roots=ip.deriv().roots()
    real=roots.real[abs(roots.imag)<1.e-8]
    inside=real[(real>0)&(real<xh)]
    x=np.r_[0.,inside,xh]
    m=ip(x)
    idx=m.argmax()
    w=x[idx]
    q=w*t*ch.chebval(2*w/xh-1,dt)
    return dict(T=t,x=w,M=m[idx],P=w*m[idx],Q=q,roots=len(inside),
                rx0=ip.deriv()(0.),end=m[idx]-m[-1])


def inputs(label):
    src=MAIN/(label+".npz")
    meta=MAIN/(label+".json")
    doc=verified(meta)
    demand(doc["passed"],"moment provenance")
    return (src,meta),doc["grid"]


def run(folder):
    info=provenance(CODE)
    rec=[]
    for name in ("coarse","fine","cold"):
        paths,grid=inputs(name)
        raw=np.load(paths[0])
        entries=[]
        saved={}
        for n,k in ((12,4),(11,4),(10,3),(12,3)):
            values,stats=pressure(raw,n,k)
            c=coeff(values)
            peaks=[float(np.max(abs(np.moveaxis(c,j,0)[-3:]))) for j in range(3)]
            saved["p%d_%d"%(n,k)]=c
            entries.append(dict(**stats,edges=peaks))
            print(name,n,k,stats,peaks,flush=True)
        folder.mkdir(exist_ok=True,parents=True)
        path=folder/(name+"_coeff.npz")
        with path.open("xb") as f:
            np.savez_compressed(f,**saved)
        rec.append(([*paths,path],dict(label=name,grid=grid,methods=entries)))
    demand(info==provenance(CODE),"source changed")
    return dict(**provenance(CODE,[p for a,b in rec for p in a]),rows=[b for a,b in rec],
                passed=True,penalty=3e-12,scope="Floating Ritz and residual estimates on grids. "
                "Polynomial verification needs separate control of interpolation and trace errors.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    dest=cli.parse_args().output.resolve()
    write(dest,run(dest.parent))
