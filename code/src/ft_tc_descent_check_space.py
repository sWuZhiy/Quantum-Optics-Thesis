"""Transfer-operator estimates on the static and time-dependent spin pressure.

Continuous imaginary time and analytic interpolation errors. Numerical traces
and polynomial coefficients are in double precision, with no directed rounding.
"""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from scipy.fft import dct,idct
from scipy.linalg import eigvalsh
from ft_tc_scaleup_dyn import standing_sectors
from ft_tc_descent_bias_profiles import unpack
from ft_tc_descent_check_modes import (FILES,MODULES,LIMIT,LENGTH,verified,demand,
                                       provenance,write,envelope)
NODES = 144


def base(length,d):
    if length==2:
        x = np.array([[0.,1.],[1.,0.]])
        z = np.diag([1.,-1.])
        eye = np.eye(2)
        diag = (-.4*np.kron(z,z)+d/2*(np.kron(z,eye)+np.kron(eye,z))).diagonal()
        return [(1,diag+length*(.2+d/2),(np.kron(x,eye)+np.kron(eye,x))/2)]
    out = []
    for mult,pieces,x in standing_sectors(length):
        diag = np.concatenate([-.2*b.diagonal()+d*s.diagonal()/2 for b,s in pieces])
        v = np.zeros((len(diag),len(diag)))
        n = x.shape[0]
        v[:n,n:] = x/2
        v[n:,:n] = x.T/2
        out.append((mult,diag+length*(.2+d/2),v))
    return out


def traces(sectors,t,h):
    return sum(mult*np.exp(-eigvalsh(np.diag(diag)+h*v,check_finite=False)/t).sum()
               for mult,diag,v in sectors)


def unit_trace(d,t,h):
    return 2*np.exp(-d/(2*t))*np.cosh(np.hypot(d,h)/(2*t))


def q_test(t,trials,n):
    """Check p_n p_5^n - q^n p_6^n - p_6^n <= 0 on [0,H]."""
    q = (trials[n]*(trials[5]/trials[6])**n-1)**(1/n)
    qmax = np.ceil(q.max()*1000)/1000+.001
    rho = 2.
    upper = LIMIT/2*(1+(rho+1/rho)/2)
    # norm(p_r) <= [2 exp(Re h/(2T))]^r
    norm = 3*(2*np.exp(upper/(2*t)))**(6*n)
    values = trials[n]*trials[5]**n-(1+qmax**n)*trials[6]**n
    inv = envelope(values,norm,rho)
    d = dct(values,type=2)/len(values)
    k = 16384
    grid = idct(d,n=k,type=2)*k
    supremum = np.max(grid)+np.pi/(2*k)*(np.arange(len(d))@abs(d))
    demand(supremum+inv["error"]<0,"subleading ratio")
    return dict(q=qmax,raw=float(q.max()),maximum=supremum,rho=rho,grid=k,**inv)


def zero(d,t):
    """Normalized infinite transfer eigenvalue at h=0."""
    x = np.array([-1.,1.])
    h = -.2*x[:,None]*x[None,:]+d*(x[:,None]+x[None,:])/4
    return float(np.linalg.eigvalsh(np.exp(-(h+.2+d/2)/t))[-1])


def fit(row,limit=LIMIT,n=152,rho=1.75):
    """Compare the pressure interpolant with a normalized 10-site trace."""
    d,t = row["delta"],row["T"]
    h = limit/2*(1+np.cos(np.pi*(np.arange(n)+.5)/n))
    p,_ = unpack(row)
    vals = h*h*p(h*h)/t
    val0 = np.log(zero(d,t))
    parts = base(10,d)
    ratio = np.array([traces(parts,t,y) for y in h])*np.exp(-10*(vals+val0))-1
    count = 2*len(row["R"])+1
    cc = dct(vals,type=2)[:count]/n
    cc[0] *= .5
    # The polynomial extends to degree 2*len(R). Include its top coefficients.
    upper = limit/2*(1+(rho+1/rho)/2)
    norm = np.abs(cc[1:])@(rho**np.arange(1,len(cc)))
    scale = (2*np.exp(upper/(2*t)-cc[0]+norm-val0))**10+1
    inv = envelope(ratio,scale,rho)
    inv2 = envelope(-ratio,scale,rho)
    return dict(limit=limit,n=n,rho=rho,norm=norm,z=val0,
                max_abs=float(np.max(abs(ratio))),error=inv["error"],
                coeff=max(inv["coeff"],inv2["coeff"]),cc=cc.tolist())


def field(d,t,g,n=640):
    H = .31
    stop = 3.
    m = 1/(16*g*g)
    xx = np.linspace(H,stop,n+1)
    parts = base(6,d)
    values = np.log(np.array([traces(parts,t,y) for y in xx]))/6
    p = np.diff(values)/np.diff(xx)
    y = np.clip(t*p/(2*m),xx[:-1],xx[1:])
    margins = m*y*y/t-values[:-1]-p*(y-xx[:-1])+np.log(zero(d,t))
    # Refine the closest cells via p_8 and smaller panels.
    fine = np.linspace(H,xx[16],129)
    parts = base(8,d)
    logs = np.log(np.array([traces(parts,t,y) for y in fine]))/8
    p = np.diff(logs)/np.diff(fine)
    y = np.clip(t*p/(2*m),fine[:-1],fine[1:])
    near = m*y*y/t-logs[:-1]-p*(y-fine[:-1])+np.log(zero(d,t))
    outer = (m*stop**2-stop/2)/t-np.log(2)+np.log(zero(d,t))
    return dict(H=H,stop=stop,n=n,slope=(2*m*stop-.5)/t,
                fine_step=fine[1]-fine[0],end=fine[-1],near=near.tolist(),
                first=float(near[0]),rest=float(margins[16:].min()),boundary=float(outer))


def headroom(d,t,r):
    """Use positive p5 and p6 powers to lower bound lambda at each left edge."""
    mesh = np.linspace(0.,LIMIT,129)
    def curve(k):
        parts = base(k,d)
        return np.array([traces(parts,t,x) for x in mesh[:-1]])
    lower = np.maximum(1.,curve(6)/curve(5))
    h = mesh[1:,None]
    capacity = (unit_trace(d,t,h+r)-unit_trace(d,t,h))/lower[:,None]
    return capacity.max(axis=0)


def runone(row):
    n = NODES
    d,t,g = row["delta"],row["T"],row["g"]
    h = LIMIT/2*(1+np.cos(np.pi*(np.arange(n)+.5)/n))
    table = {}
    for k in (2,4,5,6):
        sectors = base(k,d)
        table[k] = np.array([traces(sectors,t,y) for y in h])
    r = np.linspace(.006,.03,121)
    q2,q4 = [q_test(t,table,k) for k in (2,4)]
    fine,stat = field(d,t,g),fit(row)
    demand(min(fine["rest"],min(fine["near"]),fine["boundary"])>0,"outer tail")
    demand(stat["coeff"]+stat["error"]<1.e-7,"pressure fit")
    print(d,t,q2["q"],q4["q"],fine["first"],stat["coeff"],flush=True)
    return dict(delta=d,T=t,g=g,q2=q2,q4=q4,fit=stat,field=fine,
                r=r.tolist(),epsilon=headroom(d,t,r).tolist())


def run():
    rows = [v for f in FILES for v in verified(f)["records"] if v["L"]==12]
    return dict(**provenance((*MODULES,"descent_check_space"),FILES),passed=True,threads=1,
                numpy=np.__version__,scipy=scipy.__version__,L=LENGTH,limit=LIMIT,
                nodes=NODES,records=[runone(r) for r in rows],
                scope="Space transfer estimates, analytic interpolation errors. "
                "Finite traces and residuals in double precision.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
