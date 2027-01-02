"""Periodic spin spectra: differentiate the trace in x before integrating the response."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for name in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[name] = "1"

import numpy as np
import scipy
from numpy.polynomial import Chebyshev
from scipy.linalg import eigh
from scipy.optimize import brentq

from ft_tc_global_report import write
from ft_tc_scale_field import provenance
from ft_tc_scaleup_field_rings import sectors, demand

MODULES = ("scaleup_field_rings","scale_field","global_report","return_mechanism_ring")


def response(n,d,x):
    """Excitation energies, multiplicities and -dE/dx per site in the same eigenbasis."""
    demand(x>0,"positive x")
    h = np.sqrt(x)
    parts = []
    for mult,b,z,j in sectors(n):
        a = np.diag(-.2*b+.5*d*z)
        k = j.shape[1]
        a[k:,:k] = (.5*h)*j
        e,v = eigh(a,lower=True,check_finite=False,driver="evd")
        # The two off-diagonal blocks contribute equally to <dH/dx>.
        u = -np.sum((j@v[:k])*v[k:],axis=0)/(2*h*n)
        parts.append(np.array([e,np.full_like(e,mult),u]))
    e,w,u = np.concatenate(parts,axis=1)
    g = np.argmin(e)
    demand(w[g]==1 and int(w.sum())==1<<n,"ground state or dimension")
    demand(abs(w@u)<1e-10*(1<<n) and abs((w*u)@e/(1<<n)+.125)<1e-10,
           "derivatives of the first two trace moments")
    return float(e[g]),float(u[g]),np.array([e-e[g],w,u-u[g]])


def trace(a,t):
    """Thermal excess of pressure gradient and its first two T derivatives."""
    e,w,u = a
    b = w*np.exp(-e/t)
    b /= b.sum(axis=-1,keepdims=True)
    mu = (u*b).sum(axis=-1,keepdims=True)
    z = e-(b*e).sum(axis=-1,keepdims=True)
    cov = (u-mu)*b
    dt = (cov*z).sum(axis=-1)/t**2
    dtt = (cov*z*z).sum(axis=-1)/t**4-2*dt/t
    return np.array([mu[...,0],dt,dtt])


def integrator(m):
    """Map Gauss node values of p_x to Chebyshev coefficients of R."""
    mean = np.polynomial.Chebyshev([1.,1.])
    cols = []
    for i in range(m):
        primitive = Chebyshev.basis(i).integ(lbnd=-1)
        row,rest = divmod(primitive,mean)
        demand(abs(rest.coef).max()<1e-11,"primitive remainder")
        cols.append(np.pad(row.coef,(0,m-len(row.coef))))
    theta = (np.arange(m)+.5)*np.pi/m
    table = (2/m)*np.cos(np.outer(np.arange(m),theta))
    table[0] /= 2
    return .5*(1+np.cos(theta)),np.stack(cols,axis=1)@table


class Spectrum:
    """One local field panel, searched using analytic thermal derivatives."""
    def __init__(self,n,d,edge,m):
        nodes,self.mat = integrator(m)
        self.n,self.d,self.edge,self.m = n,d,edge,m
        self.nodes = nodes*edge
        values = [response(n,d,x) for x in self.nodes]
        self.table = np.stack([row[2] for row in values],axis=1)
        self.r0 = self.poly(np.array([row[1] for row in values]))
        self.x0 = self.solve(self.r0)
        self.p0 = self.x0*self.r0(self.x0)
        e = np.array([row[0] for row in values])
        direct = -(e/n+.2+.5*d)
        self.defect = abs(self.r0(self.nodes)*self.nodes-direct).max()

    def poly(self,v):
        z = self.mat@(v-v[0])
        z[0] += v[0]
        return Chebyshev(z,domain=[0,self.edge])

    def solve(self,r):
        slope = r.deriv()
        demand(slope(0)>0>slope(self.edge),"insufficient field panel")
        x = brentq(slope,0,self.edge,xtol=1e-16)
        demand(r.deriv(2)(x)<0, "curvature")
        return x

    def arc(self,t):
        rt,st,ct = map(self.poly,trace(self.table,t))
        r = self.r0+rt
        x = self.solve(r)
        m,s = r(x),st(x)
        b = st.deriv()(x)
        k = -x*x*r.deriv(2)(x)/m
        shift = x*x*b/(m*k)
        ds,dc = x*s,t*x*ct(x)
        sx = s+x*b
        # Subtract neither total pressures nor thermal derivatives of the ground state.
        pt = ds+m*shift
        qt = ds+dc+t*sx*shift
        p_fixed = x*sx/k
        dc_equilibrium = dc+t*sx*p_fixed/m
        zeta = t*p_fixed/(x*m)
        demand(abs(qt-dc_equilibrium-ds*(1-zeta))<1e-11, "Clapeyron response")
        return dict(T=t,x=x,g=.25/np.sqrt(m),P=x*m,Q=t*ds,Pt=pt,Qt=qt,
                    H=x*m-self.p0,kappa=k,ds=ds,dc=dc,Qt_move=t*sx*shift,
                    fixed_x_gain=self.x0*rt(self.x0),Pt_fixed_g=p_fixed,
                    dc_eq=dc_equilibrium,zeta=zeta,sx=sx,xt=shift)

    def peak(self,key,t,width):
        f = lambda y:self.arc(y)[key+"t"]
        low,high = t-width,t+width
        demand(f(low)>0>f(high),"peak guide")
        return self.arc(brentq(f,low,high,xtol=1e-14))

    def check(self,t):
        """Independent differences of log Z and mean energy at the nodal fields."""
        e,w,_ = self.table
        v = w*np.exp(-e/t)
        z = v.sum(axis=1)
        q = t*np.log(z)/self.n
        # Reference x=0 diagonal spectrum. Spins are Pauli matrices.
        b = np.arange(1<<self.n)
        up = np.array([j.bit_count() for j in range(b.size)])
        e0 = .4*up[b^((2*b)%b.size+(b>>(self.n-1)))]+self.d*up
        u = np.exp(-e0/t)
        p = q-(t/self.n)*np.log(u.sum())
        latent = p+((e*v).sum(axis=1)/z-(u@e0)/u.sum())/self.n
        rt,st,_ = map(self.poly,trace(self.table,t))
        return max(self.defect,abs(p-self.nodes*rt(self.nodes)).max(),
                   abs(latent-t*self.nodes*st(self.nodes)).max())


def sample(n,d,edge,m,p,q):
    s = Spectrum(n,d,edge,m)
    v = s.peak("Q",q,.0025 if d>.398 else .006)
    w = s.peak("P",p,min(.008,p/5))
    return dict(n=n,d=d,edge=edge,m=m,x0=s.x0,P0=s.p0,
                defect=s.check(v["T"]),P=w,Q=v)


FIELDS = [
    (.175,.53,.031,.186),
    (.2,.5,.044,.191), (.225,.45,.0614,.1944), (.25,.41,.073,.197),
    (.3,.32,.093,.1977), (.35,.18,.11,.19), (.38,.08,.119,.176),
    (.39,.05,.122,.166), (.395,.04,.124,.157), (.398,.03,.125,.1475),
    (.3992,.02,.125,.14084), (.399201,.02,.125,.14084), (.3995,.02,.125,.1383),
]


def locate(n,field,m,dlo,dhi,edge,t):
    """Find orientation changes at T_Q. These are floating-point markers only."""
    records = []

    def value(d):
        s = Spectrum(n,d,edge,m)
        v = s.peak("Q",t,.008 if d<.35 else .002)
        records.append(dict(d=d,Q=v,defect=s.check(v["T"])))
        return v[field]

    result = brentq(value,dlo,dhi,xtol=5e-10)
    best = min(records,key=lambda r:abs(r["d"]-result))
    demand(abs(best["d"]-result)<1e-10,"unrecorded root")
    demand(records[0]["Q"][field]<0<records[1]["Q"][field],"orientation")
    return dict(n=n,m=m,field=field,edge=edge,d=result,position=best["Q"],
                bracket=[dlo,dhi],calls=len(records),
                last_bracket=[max(r["d"] for r in records if r["Q"][field]<=0),
                              min(r["d"] for r in records if r["Q"][field]>=0)],
                defect=max(r["defect"] for r in records))


def run():
    src = provenance(MODULES)
    rows,roots = [],[]
    for n in (8,10,12):
        for d,edge,p,q in FIELDS:
            m = 24 if d<.3 else 16 if d<.38 else 12
            for size in ([m,m+6] if n==10 else [m]):
                r = sample(n,d,edge,size,p,q)
                rows.append(r)
                demand(r["P"]["H"]>0 and r["P"]["T"]<r["Q"]["T"] and
                       r["Q"]["H"]*(d-.3992004)>0,"peak test")
                print(n,d,size,r["P"]["H"],r["Q"]["H"],flush=True)
        for field,lo,hi,edge,t,m in (
                ("sx",.18,.2,.51,.189,18), ("dc_eq",.215,.25,.48,.194,18),
                ("dc",.245,.265,.42,.197,18), ("H",.3992,.399201,.02,.14084,12)):
            for size in ([m,m+6] if n==10 else [m]):
                u = locate(n,field,size,lo,hi,edge,t)
                roots.append(u)
                print(n,field,size,u["d"],flush=True)
    err = max(r["defect"] for r in rows+roots)
    demand(err<2e-11,"quadrature versus log trace")
    demand(provenance(MODULES)["hashes"]==src["hashes"],"source drift")
    return dict(**src, numpy=np.__version__,scipy=scipy.__version__,passed=True,
                rows=rows,roots=roots,defect=err,
                scope="Periodic spin spectra on guided local field/temperature panels. "
                      "No all-field maximization or infinite-chain error estimate.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    out = cli.parse_args().output
    demand(not out.exists(),"output exists")
    write(out,run())
