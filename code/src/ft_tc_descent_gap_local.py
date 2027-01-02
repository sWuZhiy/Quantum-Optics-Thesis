"""Post-linear shift near cold finite-ring coexistence without subtracting nearly equal readings."""
import argparse
import os
if __name__ == "__main__":
    for key in ("MKL_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"
from pathlib import Path
import json
import numpy as np
import scipy
from ft_tc_descent_gap_heat import (MODULES,SOURCE,Variation,thermal_projection,
                                    provenance,write,require)
from ft_tc_scaleup_field_gap import Doublet

HEAT=SOURCE.with_name("heat.json")
NAMES=(*MODULES,"descent_gap_local")


def control(n,p,t,a,b,s,lower=None):
    """a and b are delta-D and delta-D_x divided by the Boltzmann factor."""
    x,G,k=p["x"],p["gap"],p["kappa"]
    m=p["P"]/x
    lam=k*m
    j=x*b-a
    linear=a+j/k
    # Use a positive upper proxy even when exp(-G/t) would underflow.
    Y=np.exp(max(-G/t,-500.))
    width=2*abs(j)/lam
    r=width*Y
    ratio=(x+r)/(x-r)
    v=n/(4*np.sqrt(x-r))
    u=v/(2*(x-r))
    w=1.5*u/(x-r)
    g=G-2*v*r
    require(g>0 and r<x,"gap neighborhood")
    d2=u+2*v*v/g
    d3=w+6*v*u/g+12*v**3/g**2
    f2=(d2+(x+r)*d3)/n
    tail=s*Y*np.exp(2*v*r/t)
    l=t if lower is None else lower
    correction=tail*(2*u+4*v*v/g+6*v*v/l)/n
    relative=(r*f2+(x+r)*correction)/lam
    # Integrate F_T(x)/x^2 only to the displaced root, not to the
    # boundary of the bracket. |F| there never exceeds |Y*j|.
    error=width*(m*relative+Y*(abs(a)/x+ratio*abs(j)/(x-r)))
    return dict(T=t,gap_bound=g,derivative_error=relative,linear=linear,error=error,
                width_over_Y=width,log10_amplitude=-G/t/np.log(10.)+np.log10(abs(linear)),
                scaled_terms=[a,b,s],relative=error/abs(linear))


def corrected(a,t):
    p=a.p
    g=p["gap"]
    u=(thermal_projection(t,g,a.ordered)-thermal_projection(t,g,a.normal))/a.n
    e,_,w=a.ordered
    s=w@np.exp(-(e-g)/t)
    return control(a.n,p,t,u[0],u[1],s)

def stiffness(z,p):
    """Solve the projected linear system for the second ground-state derivative."""
    from scipy.sparse.linalg import eigsh,cg,LinearOperator
    from scipy.sparse import diags
    h=p["h"]
    H=diags(z.b+p['delta']*z.z)-h*z.flip
    a,w=eigsh(H,k=1,which="SA",v0=z.weight,ncv=32,tol=1e-14)
    state=w[:,0]
    v=z.flip@state
    f=v-state*(state@v)
    def mul(y):
        return H@y-a[0]*y+state*(state@y)
    r,err=cg(LinearOperator(H.shape,matvec=mul,dtype=float),f,rtol=1e-13)
    require(not err and np.linalg.norm(mul(r)-f)<1e-11,"ground response")
    # e''(h) = -2 <f,r> and e'(h) = -<state,v>
    return h*(state@v-2*h*(f@r))/(4*z.n*p["P"])


def across(a,l,h):
    # All temperatures in [l,h] at once, using the largest Boltzmann weights.
    p=a.p
    x,g,k=p["x"],p["gap"],p["kappa"]
    n=a.n
    norm=n/(4*np.sqrt(x))
    def scaled(data):
        e,_,w=data
        return w@np.exp(-(e-g)/h)
    s,b=scaled(a.ordered),scaled(a.normal)
    amax=h*(s+b)/n
    bmax=2*norm*s/n
    # In control() the x-radius and Boltzmann bound are evaluated at h;
    # replace the 1/t prefactor by 1/l for the derivative test.
    y=control(n,p,h,-amax,bmax,s,lower=l)
    require(y["derivative_error"]<.5,"local neighborhood")
    return dict(T=[l,h],scaled_width=y["width_over_Y"],max_derivative=y["derivative_error"])


def run():
    files=[SOURCE,HEAT]
    info=provenance(NAMES,files)
    src=json.loads(SOURCE.read_bytes())
    heat=json.loads(HEAT.read_bytes())
    require(src["passed"] and heat["passed"],"data")
    rows=[]
    for r in src["rings"][:3]:
        n=r["n"]
        z=Doublet(n)
        for v in r["fields"][2:6]:
            p=v.copy()
            d=p["delta"]
            k=stiffness(z,p)
            error=abs(p["kappa"]-k)
            require(error<1e-7,"stiffness check")
            p["kappa"]=k
            a=Variation(p,n)
            data=next(q for q in heat["rows"] if q["n"]==n and q["d"]==d)
            peak=data["peak"]["both_full"]["T"]
            triplet=[corrected(a,peak+i*peak**2/p["gap"]) for i in (-2,0,2)]
            bracket=across(a,triplet[0]["T"],triplet[-1]["T"])
            require(all(q["relative"]<.01 for q in triplet),"shift remainder")
            require([np.sign(q["linear"]) for q in triplet]==[1,1,-1],"gain direction")
            require(triplet[0]["log10_amplitude"]+.3<triplet[1]["log10_amplitude"],"strict peak")
            rows.append(dict(n=n,d=d,triplet=triplet,kappa=k,kappa_check=error,bracket=bracket))
            print(n,d,bracket,flush=True)
    require(info==provenance(NAMES,files),"source drift")
    return dict(**info,passed=True,rows=rows,threads=1,numpy=np.__version__,scipy=scipy.__version__,
                scope="Analytic nonlinear bound evaluated at numerical spectral inputs. "
                      "No roundoff enclosures on the spectral data, local branch only.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
