"""Lowest-band activation and finite momentum sampling at fixed zero-T coexistence."""
import argparse
import os
if __name__ == "__main__":
    for key in ("MKL_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"
import json
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import brentq
from ft_tc_descent_gap import require,provenance,write,ROOT,MODULES

SOURCE=ROOT/'results/runs/2027-01-02-ft-tc-descent/gap/spectra.json'
CODE=(*MODULES, 'descent_gap_band')


def harmonics(p,q):
    """Cosine series through the momentum levels and their x derivatives."""
    e,u=np.array([[s['gap'],s['gap_x']] for s in [p]+p['spectrum']]).T
    require(q in (1,2),"interpolation mode")
    f=np.array([e**q,q*u*e**(q-1)])
    y=np.fft.rfft(np.concatenate((f,f[:,-2:0:-1]),axis=1)).real/(e.size-1)
    y[:,[0,-1]]*=.5
    return y


def band(p,q,n):
    y=harmonics(p,q)
    m=np.arange(y.shape[1])
    t=2*np.pi*np.arange(n//2+1)/n
    # Subtract a constant at zero momentum so that tiny energies stay accurate.
    a,b=y@(-2*np.sin(np.outer(m,t)*.5)**2)
    g,u=p["gap"],p["gap_x"]
    a+=g**q
    b+=q*u*g**(q-1)
    require(a.min()>0 and min(a[1:])>a[0],"interpolated minimum")
    e=a**(1/q)
    w=np.full(e.size,2/n)
    w[0]=1/n
    if n%2==0:
        w[-1]=1/n
    return e,b/(q*e**(q-1)),w


def curvature(p,q):
    y=harmonics(p,q)
    m=np.arange(y.shape[1])
    g,u,k,x=[p[t] for t in ("gap","gap_x","kappa","x")]
    a,ax=-.5*y@m**2
    c,cx=y@m**4/24
    if q==2:
        a/=2*g
        ax=(ax-2*u*a)/(2*g)
        c=(c-a*a)/(2*g)
        cx=(cx-2*a*ax-2*u*c)/(2*g)
    coeff=-3*c/(4*a*a)
    coefx=-3*(cx-2*c*ax/a)/(4*a*a)
    B=-x*u
    L=1-k+x*ax/(2*a)
    require(L>0 and a>0,"positive mass and denominator")
    return dict(a=a,ax=ax,c=c,cx=cx,s=coeff,sx=coefx,B=B,L=L,
                L_ring=1-k,T_first=B/L,T_second=B/L+(x*coefx/L-1/g)*(B/L)**2)


class Dilute:
    """One-excitation pressure per site and its first variation after removing exp(-gap/T)."""
    def __init__(self,p,q,n,normal=True):
        self.p=p
        self.e,self.u,self.w=band(p,q,n)
        self.d=self.e-p["gap"]
        self.b=-p["x"]*self.u
        self.L=1-p["kappa"]
        self.g0=.8+p["delta"]
        self.normal=normal

    def scaled(self,t):
        w=self.w*np.exp(-self.d/t)
        z=np.exp(-(self.g0-self.p["gap"])/t) if self.normal else 0.
        offset=self.b-self.L*t
        value=w@offset+self.L*t*z
        derivative=w@(self.e*offset-self.L*t*t)+self.L*t*(self.g0+t)*z
        return value,derivative

    def detail(self,t):
        w=self.w*np.exp(-self.d/t)
        z=np.exp(-(self.g0-self.p["gap"])/t) if self.normal else 0.
        return dict(T=t,field=w@self.b,ordered=-self.L*t*w.sum(),normal=self.L*t*z,
                    value=self.scaled(t)[0],derivative=self.scaled(t)[1])

    def peak(self):
        p=self.p
        B=-p["gap_x"]*p["x"]
        L=self.L
        require(B>0,"positive activation")
        lo=B/L/4
        hi=min(.17,5*B/L)
        t=brentq(lambda t:self.scaled(t)[1],lo,hi,xtol=1e-17,rtol=5e-15)
        z=brentq(lambda t:self.scaled(t)[0],t,hi,xtol=1e-17,rtol=5e-15)
        v=self.scaled(t)[0]
        require(v>0 and t<z and self.scaled(t*.999)[1]>0>self.scaled(t*1.001)[1],
                'isolated activation')
        log=np.log10(v/p['kappa'])-p['gap']/(t*np.log(10.))
        return dict(T=t,Tzero=z,log10_K=log,ratio=(z-t)*p["gap"]/t**2,**{
            "balance":self.detail(t)})

def analyze(r):
    n=r['n']
    zero=r['root']
    fitted=[]
    for p in r['fields']:
        d=p['delta']
        values=[curvature(p,q) for q in (1,2)]
        z=dict(delta=d,fit=values)
        for q in (1,2):
            e,u,w=band(p,q,n)
            expected=np.array([[v["gap"],v["gap_x"]] for v in [p]+p["spectrum"]])
            require(abs(w.sum()-1)<1e-14 and np.max(abs(np.stack((e,u),axis=1)-expected))<1e-12,
                    "reproducing nodes")
        if d>=.148:
            coarse=Dilute(p,2,1024).peak()
            a=Dilute(p,2,2048).peak()
            b=Dilute(p,1,2048).peak()
            require(abs(a["log10_K"]-coarse["log10_K"])<1e-7 and
                    abs(a["T"]-coarse["T"])<1e-11,"momentum quadrature")
            z.update(square=a,linear=b,coarse=coarse,discrete=Dilute(p,2,n).peak(),
                     ordered_only=Dilute(p,2,2048,False).peak())
        fitted.append(z)
    return dict(n=n,threshold=zero['delta'],root=[curvature(zero,q) for q in (1,2)],fields=fitted)


def run():
    info=provenance(CODE,[SOURCE])
    src=json.loads(SOURCE.read_bytes())
    require(src["passed"] and provenance(MODULES)["hashes"].items()<=src["hashes"].items(),
            "spectrum metadata")
    rows=[analyze(r) for r in src['rings']]
    cases=[]
    for p in src["rings"][-1]["fields"][2:6]:
        data=[dict(m=m,**Dilute(p,2,m).peak()) for m in
              (10,14,18,24,32,40,48,60,70,80,96,128,192,256,384,512,1024,2048)]
        cases.append(dict(delta=p["delta"],samples=data))
        print(p["delta"],data[-1]["T"],data[-1]["log10_K"])
    require(info==provenance(CODE,[SOURCE]),"source drift")
    return dict(**info,passed=True,models=rows,refinement=cases,threads=1,
                numpy=np.__version__,scipy=scipy.__version__,
                scope="One-particle approximation, Fourier reconstruction from finite rings. "
                      "Momentum counts do not indicate fresh diagonalizations or photon sizes.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
