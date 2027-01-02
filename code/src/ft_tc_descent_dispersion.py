"""Continuous-momentum low-temperature expansion using uniform tangent excitations."""
import argparse
from pathlib import Path
import os
if __name__=="__main__":
    for key in ("MKL_NUM_THREADS","BLIS_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS"):
        os.environ[key]="1"
import numpy as np
from scipy.optimize import brentq
from ft_tc_descent_tangent import (MODULES, ROOT, data_source, probe, ground,
                                 tangent, gap, check, write)


CODE = (*MODULES,"descent_dispersion")


def measure(d,D,N,dx=.0002,dk=.01):
    h0 = .654-.6*(d-.1477)
    a = probe(d,D,h0,dx,dk)
    # Change variable k = pi*u^2. Nodes cluster at the band minimum.
    points,weights = np.polynomial.legendre.leggauss(N)
    u = (1+points)/2
    k = np.pi*u**2
    w = weights*u
    check(abs(w.sum()-1.)<1.e-13,"momentum measure")
    values = []
    res = []
    check(0<a['kappa']<1 and a['L']>0,"activation parameters")
    for j in (0,1,-1,2,-2):
        h = np.sqrt(a['x']+j*dx)
        q,s,m = ground(d,h,D)
        parts = tangent(s,m,d,h)
        levels = [gap(parts,p) for p in k]
        values.append([v[0] for v in levels])
        res.append(max(v[1] for v in levels))
    check(max(res)<1e-10,"tangent block eigensolver")
    e,b,c,p,q = map(np.array,values)
    g = a["gap"]
    check(e.min()>=g-5e-13 and np.min(np.diff(e))>-5e-13 and g<.8+d,"minimum")
    a.update(N=N,k=k.tolist(),weights=w.tolist(),values=values,max_residual=max(res))
    return a


def predict(a):
    d,x,N,dx,g,kappa,L = (a[key] for key in ("delta","x","N","dx","gap","kappa","L"))
    G = .8+d
    C = 1-kappa
    e,e1,e2,e3,e4 = np.array(a["values"])
    b = -x*(8*(e1-e2)-e3+e4)/(12*dx)
    w = np.array(a["weights"])
    def moment(t):
        y = w*np.exp((g-e)/t)
        u = np.exp((g-G)/t)
        pk = b-C*t
        gain = y@pk+C*t*u
        derivative = y@(e*pk-C*t*t)+C*t*(G+t)*u
        latent = y@(e+t)-(G+t)*u
        return gain,derivative,latent
    scale = a["B"]/L
    check(scale>0,"nonpositive start")
    l,r = scale/2,2*scale
    tp = brentq(lambda z:moment(z)[1],l,r,xtol=1e-20,rtol=5e-15)
    tr = brentq(lambda z:moment(z)[0],tp,r,xtol=1e-20,rtol=5e-15)
    bstar,derivative,hot = moment(tp)
    check(l<tp<tr<r and bstar>0 and hot>0,"peak and return")
    gain = bstar/kappa
    gamma = g/tp
    rat = gain/hot*kappa*gamma**2/L
    prefactor = L*tp**2.5/(g*kappa*np.sqrt(4*np.pi*a['a']))
    return dict(delta=d,D=a["D"],N=N,dx=dx,dk=a["dk"],L=L,B=a["B"],scale=scale,
                tp=tp,tr=tr,log10_K=np.log10(gain)-gamma/np.log(10.),
                log10_Qp=np.log10(hot)-gamma/np.log(10.),
                gap=g,width=(tr-tp)*g/tp**2,scaled_height=gain/prefactor,
                scaled_quotient=rat,scaled_slope=derivative)


def run():
    info = data_source(CODE)
    rows = []
    for d in (.14770,.14775,.148,.15,.16,.175):
        for D,N,dx,dk in ((6,80,.0002,.01),(8,64,.0002,.01),(8,128,.0002,.01),
                          (10,128,.0002,.01),(10,128,.0004,.02),(12,128,.0002,.01)):
            a = measure(d,D,N,dx,dk)
            result = predict(a)
            rows.append(dict(ground_and_band=a,prediction=result))
            print(d,D,N,dx,result["log10_K"],result["width"],flush=True)
    check(info==data_source(CODE),"source drift")
    return dict(**info,passed=True,rows=rows,
                scope="First variation using one ordered excitation and the lowest normal mode. "
                      "Conditional on dilute excitations and no global preemption.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",required=True,type=Path)
    write(ap.parse_args().output,run())
