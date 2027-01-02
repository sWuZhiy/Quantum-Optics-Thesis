"""Thermal-only periodic responses at the infinite variational zero-temperature reference x0(d)."""
import argparse
from pathlib import Path
import numpy as np
from ft_tc_threshold_residual import (CODE as PREV,split_poles,read_band,BPATH,
                                      provenance,demand,write,response)
from ft_tc_threshold_witness import p0
from ft_tc_threshold_band import CODE as BC

CODE=tuple(dict.fromkeys((*PREV,*BC,"threshold_witness","threshold_thermal")))
FIELDS=(.14770,.14775,.148,.149,.15,.155,.16,.17,.175,.18,.185,.19,.195,.20,.205,.21,.22)


def activated(n,d,x,k,a,temperatures):
    e,w,u=a
    first,other,kid=split_poles(n,a)
    g=min(e[first])
    r=[]
    for T in temperatures:
        # Thermal increments of p and x*p_x, times exp(g/T). Normal pressure
        # is analytic in infinite volume, with no tunneling ring degeneracy.
        scale=np.exp(-g/T)
        y=np.zeros_like(e)
        y[e>1.e-10]=w[e>1.e-10]*np.exp((g-e[e>1.e-10])/T)
        gap=.8+d
        b=-np.expm1(-d/T)
        U=2*np.exp((g-gap)/T)/(b+np.sqrt(b*b+4*np.exp(-gap/T)))
        norm=T*(np.log1p(scale*U)/scale if scale>1.e-250 else U)
        z=y.sum()
        f=T/n*(np.log1p(scale*z)/scale if scale>1.e-250 else z)
        v=x*(u@y)/(1+scale*z)
        a1=(x*(u[first]@y[first])-(1-k)*T*y[first].sum()/n)/k
        h=(v-(1-k)*(f-norm))/k
        demand(h!=0 and g<gap,"scaled signal")
        r.append(dict(T=T,sign=int(np.sign(h)),log10_abs=np.log10(abs(h))-g/T/np.log(10.),
                      scaled=h,ordered=f,reference=norm,one=a1,other=h-a1-(1-k)*norm/k))
    return dict(n=n,gap=g,minimum_B=x*n*u[e==g][0],values=r)


def run():
    info=provenance(CODE,[BPATH])
    b=read_band()
    rows=[]
    for d in FIELDS:
        x,k,B,L=[p0(b,d,j) for j in ("x","kappa","B","L")]
        demand(B>0 and L>0,"positive side")
        t=np.interp(d,[.1477,.175,.19,.20,.21,.22],[.000009,.029,.04,.046,.053,.059])
        ts=[.5*B/L,.75*B/L,t]
        vals=[activated(n,d,x,k,response(n,d,x)[-1],ts) for n in (8,10,12,14)]
        rows.append(dict(d=d,x=x,kappa=k,B=B,L=L,ring=vals))
        print(d,[(v["sign"],round(float(v["log10_abs"]),6)) for v in vals[-1]["values"]],flush=True)
    demand(info==provenance(CODE,[BPATH]),"input drift")
    return dict(**info,passed=True,rows=rows,
            scope="Hybrid diagnostic: periodic excitation increments, infinite normal pressure "
                  "and variational x0,kappa. First variation, not full finite-ring maxima.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
