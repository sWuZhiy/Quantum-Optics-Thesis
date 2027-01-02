"""Non-Gaussian comparison in total variation, conditional on numerical inputs."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from scipy.special import ndtr
from ft_tc_descent_check import BASE,demand,provenance,write,verified
from ft_tc_descent_check_mix import (settings,FILES,MODULES,normal_tv)
from ft_tc_descent_check_modes import LIMIT,LENGTH,CHIMAX
from ft_tc_descent_bias_profiles import unpack

SOURCE = [BASE/(f+".json") for f in ("modes","space","gauss")]
CODE = (*MODULES,"descent_check_modes","descent_check_space","descent_check_gauss",
        "descent_check_bound")
CUT = 18.


def transfer(space,n,s=18.,length=LENGTH):
    """Cauchy estimate for the log pressure after removing degree zero and one."""
    q = space["q4"]["q"]
    q2 = space["q2"]["q"]
    r = np.array(space["r"])
    eps = np.array(space["epsilon"])
    delta = np.sqrt(s/n)
    ok = (r>delta)&(q+2*eps<1)
    demand(np.any(ok) and n>=length,"spectral separation")
    r = r[ok]
    eps = eps[ok]
    z = (q+eps)/(1-eps)
    hs = (q2+(eps/(1-eps-q))**2+eps)/(1-eps)
    a = hs**2*z**(length-2)
    demand(max(a)<1,"trace log branch")
    # B_N/B_L <= L/N by monotonicity, no underflow needed.
    val = -np.log1p(-a)/length*(1+length/n)/(r*(r-delta))
    j = int(np.argmin(val))
    return dict(a=val[j],radius=r[j],defect=eps[j],q=q,q2=q2,ratio=z[j],trace=a[j])


def moments(t,g,chi,d):
    """Covariance domination and bounds for E Q, E Q^2, and E V4/(24 L)."""
    k = np.arange(1.,129.)
    free = 8*g*g/((2*np.pi*t*k)**2)
    force = 8*g*g/(1+(2*np.pi*t*k)**2-8*g*g*chi)
    # c_k = chi_k * force/2. Sum both signs.
    individual = np.minimum(chi,(d/2+.8)/(2*np.pi*t*k)**2)
    a = force*individual
    mean = a.sum()+chi*free[-1]*k[-1]
    square = mean**2+(a*a).sum()+(chi*free[-1])**2*k[-1]/3
    peak = t*force[0]
    return dict(Q=mean,Q2=square,peak=peak,U4=peak*(LENGTH/2)**2*mean/(4*t**2),
                U=LENGTH*square/2)


def control(modes,n,s):
    """Positive and negative unnormalized residual on the norm ball."""
    t,g = modes["T"],modes["g"]
    beta = 1/t
    chi = modes["chi"]["coeff"]+modes["chi"]["error"]
    side = .5*np.sqrt(2*modes["A33"]["total"]/n)
    moment = moments(t,g,chi,modes["delta"])
    qmax = beta*chi*s/2
    u = beta*LENGTH*np.sqrt(s/n)/2
    dmax = u*qmax/3
    rmax = np.exp(u)*u*u*qmax/12
    scale = lambda x:np.expm1(x)/x
    positive = np.exp(rmax)*scale(dmax)*side+scale(rmax)*np.exp(u)*moment["U4"]/n
    negative = side+np.exp(2*u)*moment["U"]/n
    return dict(plus=positive,minus=negative,side=side,dmax=dmax,rmax=rmax,
                chi=chi,qmax=qmax,u=u,**moment)


def tail(row,space,n,s,per):
    """True spin mass outside the retained region, relative to static mass."""
    t,g = row["T"],row["g"]
    m = 1/(16*g*g)
    f = space["field"]
    high = ((f["stop"]-f["end"])*np.exp(-n*f["rest"])+
            np.exp(-n*f["boundary"])/(n*f["slope"]))
    near = np.sum(np.exp(-n*np.array(f["near"])))*f["fine_step"]
    # Exact static trace >= exp(N log(lambda(0))) for h real.
    den = np.sqrt(np.pi*t/(m*n))
    p,_ = unpack(row)
    edge = .05
    derivative = np.sum(abs(p.deriv().coef))
    worst = max(0.,m-p(0.)+edge**2*derivative)
    den = max(den,2*edge*np.exp(-n*(per+edge**2*worst/t)))
    mu = 2*(high+near)/den
    width = LIMIT-f["H"]
    rms = 8*g*g/(12*t)
    shift = 2*ndtr(-width*np.sqrt(n/rms))
    factor = 2*t*np.sinh(.5/t)
    # Largest free bridge modes +/-1 form an exponential. The expectation
    # of exp(tail/(2 lambda_1)) over higher modes telescopes to exactly 2.
    kinetic = 2*np.exp(-s/(2*(8*g*g/(4*np.pi**2*t))))
    demand(mu<1 and width>0,"static truncation")
    return dict(static=mu,den=den,shift=shift,free=kinetic,trace=rms,ratio=factor,
                plus=factor*(kinetic+mu+shift)/(1-mu),minus=kinetic)


def static(space,gauss,n):
    """Compare actual static N pressure and continuous L=8 modes to their fits."""
    q2 = space["q2"]["q"]
    q = space["q4"]["q"]
    c = space["fit"]
    val = c["coeff"]+c["error"]
    per = (-np.log1p(-val)+np.log1p(q2*q2*q**8))/10
    demand(n>=24,"static trace")
    ring = np.log1p(q2*q2*q**22)
    gap = n*per+ring+gauss["log_bound"]
    # TV under an unnormalized weight exp(delta), |delta|<=gap.
    mix = np.expm1(gap)
    spread = float(normal_tv(np.array([1/(1-gauss["variance_bound"]/gauss["v_min"])]))[0])
    return dict(per=per,ring=ring,exponent=gap,weight=mix,variance=spread,total=mix+spread)


def estimate(row,n,modes,space,gauss,s=CUT):
    for r in (modes,space,gauss):
        demand(all(row[k]==r[k] for k in ("delta","T","g")),"same parameters")
    c = control(modes,n,s)
    fit = static(space,gauss,n)
    t = tail(row,space,n,s,fit["per"])
    sp = transfer(space,n,s)
    a = sp["a"]
    high = np.exp(a*s)*(c["plus"]+a*t["trace"])+t["plus"]
    low = c["minus"]+a*t["trace"]+t["minus"]
    tv = max(low,high)
    return dict(delta=row["delta"],T=row["T"],g=row["g"],N=n,S=s,
                spin=sp,cavity=c,tail=t,fit=fit,plus=high,minus=low,
                physical=tv,total=tv+fit["total"])


def inputs():
    source = [verified(f)["records"] for f in SOURCE]
    def lookup(row):
        def find(doc):
            return next(r for r in doc if r["delta"]==row["delta"] and r["T"]==row["T"])
        return list(map(find,source))
    return lookup


def run():
    cases = []
    fetch = inputs()
    for row,n,budget in settings():
        res = estimate(row,n,*fetch(row))
        print(row["delta"],row["T"],n,res["total"],budget,flush=True)
        cases.append(dict(**res,budget=budget))
    return dict(**provenance(CODE,[*SOURCE,*FILES]),passed=True,threads=1,
                numpy=np.__version__,scipy=scipy.__version__,L=LENGTH,limit=LIMIT,
                records=cases,scope="Analytic comparison with floating input estimates. "
                "Does not include event quadrature, parameter drift or directed rounding.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
