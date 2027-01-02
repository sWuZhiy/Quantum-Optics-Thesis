"""Off-grid checks with response insertions and direct traces up to 14 sites."""
import argparse
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from ft_tc_return_mechanism_ring import MODULES,response
from ft_tc_threshold_witness import (CODE as PREV,FINE,read_band,BPATH,interpolant,p0,
                                      provenance,demand,write)
from ft_tc_threshold_moments import normal,MAIN

CODE=tuple(dict.fromkeys((*PREV,*MODULES,"threshold_insertions")))
FIELDS=(.14,.145,.147693,.151,.175,.19,.20,.21,.22,.23,.25,.275,.30,.32,.34,.36,.37,.38)


def spectrum(n,d,x,temps):
    e0,u0,(a,w,u)=response(n,d,x)
    t=np.array(temps)
    mass=np.exp(-a[None,:]/t[:,None])*w
    z=mass.sum(axis=1)
    return np.stack((np.log(z)-e0/t,(u0+mass@u/z)*n/t),axis=-1)


def quotient(n,k,logz,deriv,t):
    """Logarithmic derivative of a filtered transfer eigenvalue. v and scale frozen."""
    r=n-2*k
    l=logz[n-3]-logz[n-4]
    m=np.exp(logz[r-3:n-2]-np.arange(r,n+1)*l)
    mp=m*deriv[r-3:n-2]
    idx=np.add.outer(np.arange(k),np.arange(k))
    a,b,c=(m[idx+j] for j in range(3))
    ap,bp=(mp[idx+j] for j in range(2))
    v=eigh(b,a+3.e-12*np.eye(k),subset_by_index=(k-1,k-1))[1][:,-1]
    q=v@a@v
    z=(v@b@v)/q
    diff=((v@bp@v)/z-v@ap@v)*t/q
    return dict(n=n,k=k,p=t*(l+np.log(z)),px=diff,variance=(v@c@v)/q-z**2)


def section(d,b,c):
    x0=p0(b,d,"x")
    base=p0(b,d)
    t=np.interp(d,[.14,.151,.175,.19,.20,.21,.22,.25,.29,.32,.35,.38],
        [.058,.058,.029,.04,.046,.053,.059,.073,.089,.10,.11,.119])
    # Independent probes at the zero-temperature reference, including temperatures
    # between the nodes of the 3D fit. Local first variation only.
    a=next(s for s in b if s["bounds"][0]<=d<=s["bounds"][1])
    from ft_tc_threshold_band import fit
    k=fit(a["steps"][-1]["raw"],"kappa",a["bounds"])(d)
    ts=[t,.061,.141,.177,.209]
    table=np.stack([spectrum(n,d,x0,ts) for n in range(3,15)],axis=1)
    vals=[]
    for (logz,u),T in zip(table.transpose(0,2,1),ts):
        pN=T*normal(d,T)[0]
        q=[]
        for n,j in ((10,3),(11,4),(12,4),(13,4),(14,4),(14,5)):
            w=quotient(n,j,logz,u,T)
            D=w['p']-pN
            w['linear']=(x0*w["px"]-base-(1-k)*(D-base))/k
            w['Rx']=(x0*w["px"]-D)/x0**2
            q.append(w)
        if T>=.032:
            h=interpolant(c,d,T)
            g=h.deriv()(x0)
            dp=x0*h(x0)-q[-1]["p"]+pN
            dg=g-q[-1]["Rx"]
        else:
            dp=dg=None
        vals.append(dict(T=T,logz=logz.tolist(),derivative=u.tolist(),rows=q,
                         pressure_drift=dp,slope_drift=dg))
    print(d,x0,[q['linear'] for q in vals[0]["rows"]][-4:],flush=True)
    return dict(d=d,x=x0,P0=base,kappa=k,probes=vals)


def run():
    info=provenance(CODE,[BPATH,FINE])
    b=read_band()
    c=np.load(FINE)["p12_4"]
    rows=[section(d,b,c) for d in FIELDS]
    demand(info==provenance(CODE,[BPATH,FINE]),"input drift")
    return dict(**info,rows=rows,passed=True,
                scope="Numerical response insertions at fixed fields. The linearized jump "
                      "is not an estimate of a large nonlinear displacement.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
