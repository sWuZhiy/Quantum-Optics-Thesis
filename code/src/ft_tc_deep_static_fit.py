"""Recover a rounded thermal step from temperatures and mean readings alone.

The fitter has no dependency on the microscopic generator or its parameters.
"""
from functools import lru_cache

import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit, roots_legendre


@lru_cache(maxsize=2)
def _blur(degree=32):
    a,b = roots_legendre(degree)
    return a,b*.5


def _step(z,blur):
    if not blur:
        f = expit(z)
        return np.column_stack((np.ones_like(z),z,f,z*f,z*z*f*(1-f)))
    x,w = _blur()
    u = z[:,None]+blur*x
    f = expit(u)
    return np.column_stack((np.ones_like(z),z,f@w,(u*f)@w,(u*u*f*(1-f))@w))


@lru_cache(maxsize=4)
def _rule(degree):
    nodes,w = roots_legendre(degree)
    knots = (0.,.5,1.,1.2,2.,3.)
    u = np.concatenate([(.5*(a+b+(b-a)*nodes))**2 for a,b in zip(knots,knots[1:])])
    weights = np.concatenate([.5*(b-a)*w for a,b in zip(knots,knots[1:])])
    return u,weights,u*(u-1)**2


def moments(z,a,degree=48):
    """Canonical sextic E[u], its derivative in z and in log(a)."""
    u,w,b = _rule(degree)
    ex = np.asarray(z)[:,None]*u-a*b
    law = w*np.exp(ex-np.amax(ex,axis=1,keepdims=True))
    law /= np.sum(law,axis=1,keepdims=True)
    mean = np.sum(law*u,axis=1)
    du = u-mean[:,None]
    return mean,np.sum(law*du*du,axis=1),-a*np.sum(law*du*b,axis=1)


def inverse(temperatures,readings,n,fit,degree=48):
    """Alternative nonperturbative inverse. Only the prior step fit is used.

    The fit estimates the barrier coefficient rather than taking it from the
    generator. Offset, slope, jump, center, width, log barrier are free.
    """
    t,y = map(np.asarray,(temperatures,readings))
    coord = (t-fit["center"])/fit["width"]
    use = abs(coord)<=10.
    x = coord[use]
    dat = (y[use]-fit["background"])/fit["p"]
    if len(dat)<24 or min(-x[0],x[-1])<8:
        raise ValueError("surround the fitted step")
    # Reuse the last integral for both callbacks.
    @lru_cache(maxsize=1)
    def system(b,d,p,m,s,k):
        z,a = (x-m)*np.exp(-s),np.exp(k)
        y0,dz,dk = moments(z,a,degree)
        j = np.column_stack((np.ones_like(x),x,y0,-p*np.exp(-s)*dz,-p*z*dz,p*dk))
        return b+d*x+p*y0-dat,j
    alpha = .5/max(fit["q"]/fit["p"],.0002)
    start = [0,0,1,0,0,np.log(np.clip(alpha,3,2500))]
    ans = least_squares(lambda v:system(*v)[0],start,jac=lambda v:system(*v)[1],
            bounds=([-np.inf,-np.inf,.25,-3,-.7,0.],[np.inf,np.inf,3.,3,.7,np.log(5000)]),
            gtol=1.e-11,xtol=1.e-11,ftol=1.e-11,max_nfev=80)
    if not ans.success or np.any(ans.active_mask):
        raise ValueError("sextic inversion degenerate")
    b,d,p,m,s,k = ans.x
    center = fit["center"]+m*fit["width"]
    width = fit["width"]*np.exp(s)
    amplitude = p*fit["p"]
    test = (abs(coord)>10)&(abs(coord)<=13)
    xv = coord[test]
    r = (fit["background"]+fit["p"]*(b+d*xv)
         +amplitude*moments((xv-m)*np.exp(-s),np.exp(k),degree)[0]-y[test])
    return dict(center=center,width=width,P=amplitude,Q=center**2/(width*n),a=np.exp(k),
                background=fit["background"]+fit["p"]*b,slope=fit["p"]*d,n_fit=len(dat),
                condition=np.linalg.cond(ans.jac),
                outer_max_over_p=max(abs(r))/amplitude if np.any(test) else None,
                rms_over_p=np.sqrt(np.mean(ans.fun**2))/p)


def fit_packet(scans):
    """Only the temperature grid, mean and size enter the fitting functions."""
    answers = {}
    for key,sweep in scans.items():
        previous = None
        answers[key] = []
        for scan in sweep:
            t,y,n = scan["T"],scan["mean"],scan["N"]
            f = recover(t,y,n)
            g = inverse(t,y,n,f)
            g2 = inverse(t,y,n,f,degree=72)
            alt = [recover(t,y,n,half=a) for a in (8.,12.)]
            row = dict(N=n,fit=f,sextic=g,
                       quadrature_delta=max(abs(g[v]/g2[v]-1) for v in ("P","Q")),
                       alternative=[dict(P=z["P_corrected"],Q=z["Q_corrected"]) for z in alt])
            if previous is not None:
                if n!=2*previous["N"]:
                    raise ValueError("need doubled sizes for extrapolation")
                old = previous["fit"]
                row["extrapolated"] = dict(P=2*f["p"]-old["p"],Q=2*f["Q"]-old["Q"])
            previous = row
            answers[key].append(row)
    return answers


def recover(temperatures,readings,n,half=10.,jitter=0.):
    """Variable projection on a regular grid. Return raw and corrected estimates.

    The observations should have an increasing step and smooth background.
    This is a local model, not a test for existence of a first-order boundary.
    """
    t,y = (np.asarray(v,dtype=float) for v in (temperatures,readings))
    if (n<=0 or jitter<0 or not 6<=half<=14 or t.ndim!=1 or len(t)<45 or t.shape!=y.shape
            or not np.all(np.isfinite(t+y)) or min(t)<=0 or np.ptp(y)==0):
        raise ValueError("incompatible scan")
    h = (t[-1]-t[0])/(len(t)-1)
    if h<=0 or np.max(np.abs(np.diff(t)/h-1))>1.e-5:
        raise ValueError("need a regular increasing grid")
    x = (t-t[0])/h
    y0,dy = np.mean(y),np.ptp(y)
    v = (y-y0)/dy
    # A six-bin chord locates the rise without differentiating noisy samples.
    d = (v[6:]-v[:-6])/6.
    mu = int(np.argmax(d))+3
    if d[mu-3]<=0 or min(mu,len(t)-1-mu)<12:
        raise ValueError("no interior rise")
    guess = [mu,np.log(np.clip(.25/d[mu-3],1.25,len(t)/15))]

    def fit(keep,start):
        a,b = x[keep],v[keep]
        def residual(par,report=False):
            mat = _step((a-par[0])*np.exp(-par[1]),jitter/h*np.exp(-par[1]))
            w = np.linalg.lstsq(mat,b,rcond=None)[0]
            r = mat@w-b
            return (w,r) if report else r
        answer = least_squares(residual,start,
            bounds=([a[0]+2.,0.],[a[-1]-2.,np.log(len(t)/10)]),
            gtol=1.e-11,xtol=1.e-11,ftol=1.e-11,max_nfev=80)
        if not answer.success:
            raise ValueError("step fit did not converge")
        return answer.x,residual(answer.x,True)

    start,_ = fit(slice(None),guess)
    coord = (x-start[0])*np.exp(-start[1])
    keep = abs(coord)<=half
    if len(x[keep])<24 or min(-min(coord),max(coord))<.90*half:
        raise ValueError("no side windows")
    pars,(w,r) = fit(keep,start)
    m,s = pars[0],np.exp(pars[1])
    center,width = t[0]+h*m,h*s
    z = (x[keep]-m)/s
    p,q = dy*w[2:4]
    if p<=0 or s<1.01 or min(-z[0],z[-1])<4:
        raise ValueError("unresolved positive step")
    values = y[keep]
    def wing(sign):
        k = sign*z>=.6*half
        if np.sum(k)<3:
            raise ValueError("insufficient wing")
        return np.polynomial.polynomial.polyfit(z[k],values[k],1)[0]
    heat = center**2/(n*width)
    return dict(center=center,width=width,n_fit=len(z),step=h,
                offsets=[z[0],z[-1]],rms_over_p=np.sqrt(np.mean(r*r))*dy/p,
                raw=values[-1]-values[0],wings=wing(1)-wing(-1),
                background=y0+dy*w[0],slope=dy*w[1],skew=dy*w[4],
                p=p,q=q,Q=heat,P_corrected=p+3*q,Q_corrected=heat*(1+3*q/p))
