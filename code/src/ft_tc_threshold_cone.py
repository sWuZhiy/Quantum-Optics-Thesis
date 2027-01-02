"""One-band sufficient sign tests for all fields beyond the ordered zero-T maximum."""
import argparse
from pathlib import Path
import numpy as np
from numpy.polynomial import chebyshev as ch
from ft_tc_descent_tangent import ground,tangent,gap,data_source,check,write
from ft_tc_threshold_ritz import coeff,line
from ft_tc_threshold_band import fit,nodes
from ft_tc_threshold_corridor import (read_band,BPATH,coord,ints,CODE as PREV)
from ft_tc_threshold_boxes import prove, Box, S

CODE=(*PREV,"threshold_cone")
DOM=(.14,.151)
XHI=1.60
GRIDS=((5,5,14,22),(7,8,19,30),(9,10,24,40))


def fit_surface(D,m,n,r,p0):
    # Natural coordinates (d, w=(x-x0)/(1.6-x0), y=cos(k)).
    ds=nodes(m,*DOM)
    ys=np.linspace(0.,np.pi,r+1)
    e=[]
    resid=0.
    for d in ds:
        row=[]
        for x in nodes(n,p0(d),XHI):
            h=np.sqrt(x)
            _,s,b=ground(d,h,D)
            a=tangent(s,b,d,h)
            samples=[gap(a,k) for k in ys]
            resid=max(resid,max(v[1] for v in samples))
            row.append([v[0] for v in samples])
        e.append(row)
    check(resid<1.e-10,"eigenvalue residual")
    return coeff(np.array(e)),resid


def divide(c,axis,den):
    # Apply analytic polynomial division to slices, allowing constant at the endpoint.
    u=np.moveaxis(c,axis,0)
    v=np.zeros_like(u[:-1])
    for idx in np.ndindex(u.shape[1:]):
        a,b=ch.chebdiv(u[(slice(None),*idx)],den)
        v[(slice(0,len(a)),*idx)]=a
    return np.moveaxis(v,0,axis)


def times_d(c,f):
    q=np.zeros((c.shape[0]+len(f)-1,*c.shape[1:]))
    for i,v in enumerate(f):
        for j in range(len(c)):
            q[i+j]+=.5*v*c[j]
            q[abs(i-j)]+=.5*v*c[j]
    return q


def diagnostics(c,x):
    # b=-x epsilon_x. Multiply b by length(d)=1.60-x0 to avoid reciprocals.
    w=coord(ch.chebder(c,axis=1,scl=2),1,.5,.5)
    full=np.zeros_like(w)
    full[:,:-1,:]=ch.chebder(c,axis=1,scl=2)
    length=-x.copy()
    length[0]+=XHI
    nb=times_d(w,length)+times_d(full,x)
    # (eps(k)-eps(0))/z, (b(0,0)-b(0,k))*length/z and -length*b_w
    ratio=divide(c,2,[.5,-.5])
    diff=divide(line(nb,-1,1)[:,None,:],2,[.5,-.5])
    slope=ch.chebder(nb,axis=1,scl=2)
    diff[:len(length),0,0]-=.18*length
    slope[:len(length),0,0]-=.18*length
    g0=line(line(c,-1,1),1,1)
    vals=dict(disp_min=ratio.copy(),disp_max=-ratio,diff=diff,slope=slope,
              x0=x.copy(),length=length.copy(),gap=.54*np.eye(1,len(g0))[0]-g0)
    vals["x0"][0]-=.40
    vals["length"][0]-=1.1
    vals["disp_min"][0,0,0]-=.58
    vals["disp_max"][0,0,0]+=1.25
    return vals


def replay(pack):
    def rule(a):
        if a[0].lo>0:
            return 1,a[0].lo
    return {k:prove([Box(pack[k])],rule) for k in pack}


def run(folder):
    a=read_band()[0]
    p0=fit(a['steps'][-1]['raw'],'x',a['bounds'])
    info=data_source(CODE,[BPATH])
    prev=None
    rec=[]
    for D,m,n,r in GRIDS:
        x=p0.convert(domain=DOM).coef
        c,res=fit_surface(D,m,n,r,p0)
        m0=diagnostics(c,x)
        pack={k:ints(p) for k,p in m0.items()}
        proof=replay(pack)
        drift={}
        if prev:
            for k,q in m0.items():
                p=prev[k]
                drift[k]=np.sum(abs(q-np.pad(p,tuple((0,i-j) for i,j in zip(q.shape,p.shape)))))
        prev=m0
        rec.append(dict(D=D,m=m,n=n,r=r,residual=res,proof=proof,drift=drift))
        print(D,{k:(v["count"],v["min_slack"]/S) for k,v in proof.items()},drift,flush=True)
    dest=folder/"cone.npz"
    check(info==data_source(CODE,[BPATH]),"input drift")
    with dest.open("xb") as f:
        np.savez_compressed(f,surface=c,branch=x,**pack)
    return dict(**data_source(CODE,[BPATH,dest]),passed=True,grids=rec,
                scope="Signs on interpolated one-band dispersion. No uniform bound on the "
                      "full thermal pressure or the exact infinite dispersion.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    dest=cli.parse_args().output.resolve()
    write(dest,run(dest.parent))
