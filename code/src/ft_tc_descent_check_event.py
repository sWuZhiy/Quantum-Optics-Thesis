"""Continuous two-size event witnesses using the fitted Gaussian as a reference."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from scipy.fft import dct
from scipy.optimize import brentq
from scipy.special import ndtr,roots_legendre,softmax
from numpy.polynomial import Chebyshev
from ft_tc_descent_check_bound import (CODE,FILES,SOURCE,LIMIT,inputs,estimate,settings,
                                       unpack,provenance,verified,write,demand,BASE)
from ft_tc_descent_bias_readout import Centroid,stress

ORDER = 8
CELLS = 8192
RADIUS = 1.e-4
GAIN = .001
CUTOFF = .2
MODULES = (*CODE,"descent_bias_readout","descent_check_event")


def disk_bound(poly,radius):
    """Uniform modulus on the union of radius-r disks centered on [0,H]."""
    # The j-th Chebyshev derivatives attain their absolute maxima at +1.
    demand(np.allclose(poly.domain,[0.,LIMIT]),"polynomial interval")
    return Chebyshev(abs(poly.coef))(1+2*radius/LIMIT)


def polynomials(row):
    p,coeff = unpack(row)
    d,t,g = row["delta"],row["T"],row["g"]
    m = 1/(16*g*g)
    degree = max(2*len(p.coef),2*len(coeff[0].coef))
    def convert(f):
        k = degree+1
        h = LIMIT/2*(1+np.cos(np.pi*(np.arange(k)+.5)/k))
        a = dct(f(h),type=2)/k
        a[0] /= 2
        return Chebyshev(a,domain=[0.,LIMIT])
    return (convert(lambda h:h*h*(m-p(h*h))/t),
            convert(lambda h:coeff[0](h*h)),convert(lambda h:coeff[1](h*h)))


def analytic(row,n,cells,order,radius=RADIUS):
    D,ell,v = polynomials(row)
    g = row["g"]
    # Real bound inf D. Oversampling controls the extrema between grid points.
    k = 65536
    pts = np.linspace(0.,LIMIT,k+1)
    sec = disk_bound(D.deriv(2),radius)
    inf = np.min(D(pts))-sec*(LIMIT/k)**2/8
    ln = disk_bound(ell,radius)+n*(-inf+.5*radius*radius*sec)
    var = v.coef[0]-np.sum(abs(v.coef[1:]))
    deriv = disk_bound(v.deriv(),radius)
    minimum = var-radius*deriv
    demand(minimum>0 and abs(ln)<12,"analytic neighborhood")
    off = CUTOFF+(LIMIT+radius)/(4*g)
    imag = radius*np.sqrt(n/minimum)*(1/(4*g)+off*deriv/(2*minimum))
    # Upper bound on the modulus of a two-tail event integrand.
    mod = 2*np.exp(ln)*(1+imag*np.exp(imag**2/2)/np.sqrt(2*np.pi))
    q = LIMIT/(2*cells*radius)
    error = 2*LIMIT*mod*q**(2*order)/(1-q)
    return dict(inf=inf,second=sec,minimum=minimum,ln=ln,imag=imag,
                modulus=mod,q=q,error=error)


class Reference:
    def __init__(self,row,n,cells=CELLS,order=ORDER):
        p,coeff = unpack(row)
        u,w = roots_legendre(order)
        h = ((np.arange(cells)[:,None]+(u+1)/2)*LIMIT/cells).ravel()
        x = h*h
        g = row["g"]
        m = 1/(16*g*g)
        logw = (np.log(np.tile(w,cells)*LIMIT/(2*cells))+
                n*x*(p(x)-m)/row["T"]+coeff[0](x))
        self.norm = np.exp(logw).sum()
        self.weight = softmax(logw)
        self.y = h/(4*g)
        self.invsd = np.sqrt(n/coeff[1](x))
        self.audit = analytic(row,n,cells,order)
        eps = self.audit["error"]
        demand(eps<self.norm,"positive mass")
        self.error = 2*eps/(self.norm-eps)

    def above(self,cut):
        demand(0<=cut<=CUTOFF,"event cutoff")
        a,b = (cut-self.y)*self.invsd,(cut+self.y)*self.invsd
        return self.weight@(ndtr(-a)+ndtr(-b))


def events(ref,cut,gate,side,gain):
    low = gate/(1-gain)
    high = gate/(1+gain)
    if side<0:
        edge = cut/(1-gain)
        good = ref.above(edge)
        bad = ref.above(high)-good
    else:
        edge = cut/(1+gain)
        bad = ref.above(edge)
        good = ref.above(low)-bad
    demand(0<min(good,bad) and edge>low,"votes")
    return good,bad


def required(good,bad):
    if good<=bad:
        return None
    loss = (np.sqrt(good)-np.sqrt(bad))**2
    return int(np.ceil(np.log(.00125)/np.log1p(-loss)))


def case(row,n,k,gate,fetch,baseline=None):
    """Check both medians with a signed temperature-independent decision rule."""
    model = [Centroid(row,j,order=32).median(gate,False)["median"] for j in (n,k)]
    P0 = row["P0"]
    ext = (k*model[1]-n*model[0])/(k-n)-P0
    E = row["P"]-P0
    eps = .95*abs(ext)*(k-n)/(k+n)
    vals = []
    info = fetch(row)
    for i,size in enumerate((n,k)):
        cmp = estimate(row,size,*info)
        ref = Reference(row,size)
        costs = []
        for side in (-1,1):
            cut = np.sqrt(model[i]+side*eps)
            a,b = events(ref,cut,gate,side,GAIN)
            tol = cmp["total"]+2*ref.error+coupling(row,size)
            rate = required(a-tol,b+tol) if a>tol else None
            costs.append(dict(side=side,cut=cut,good=a,bad=b,radius=(a-b)/2,limit=tol,
                              shots=rate,margin=(a-b)/2-tol))
            if baseline:
                record = baseline["tests"][2*i+int(side>0)]
                costs[-1]["comparison"] = max(abs(a-record["good"]),abs(b-record["bad"]))
        counts = [v["shots"] for v in costs]
        vals.append(dict(N=size,drift=coupling(row,size),weight=ref.norm,quadrature=ref.audit,
                         event_error=ref.error,tests=costs,estimate=cmp,
                         shots=None if None in counts else max(counts)))
    margin = min(v["margin"] for a in vals for v in a["tests"])
    return dict(delta=row["delta"],T=row["T"],g=row["g"],N=n,K=k,gate=gate,
                centers=model,ext=ext,E=E,P0=P0,relative=abs(ext/E-1),epsilon=eps,
                signs=bool(E*ext>0),margin=margin,details=vals)


# At most this absolute drift in the model's coupling, independently by size.
DRIFT = 1.e-11


def coupling(row,n):
    g = row["g"]+DRIFT
    t = row["T"]
    return DRIFT*n/t*np.sqrt(g*g+.25/np.tanh(.5/t)/n)


def edge(ref,gate,gain,side,loss):
    """Worst-case threshold at which one vote balances the other."""
    # solve q(c/(1+side*gain)) = q(gate/(1-side*gain))/2 - side * loss
    half = ref.above(gate/(1-side*gain))/2
    root = brentq(lambda w:ref.above(w)-half+side*loss,
                  gate/(1-gain),CUTOFF,xtol=2.e-15)
    return (root*(1+side*gain))**2


def quick(rows,fetch):
    from functools import lru_cache
    @lru_cache(None)
    def ref(t,n):
        return Centroid(rows[t],n,order=20,end=.32)
    @lru_cache(None)
    def err(t,n):
        return estimate(rows[t],n,*fetch(rows[t]))["total"]+coupling(rows[t],n)
    @lru_cache(None)
    def med(t,n,k):
        gate = k*np.sqrt(rows[t]["P0"])
        v = ref(t,n)
        class Integrator:
            def above(self,cut):
                return v.integral(cut)[0]/v.norm[0]
        val = v.median(gate,False)["median"]
        lo,hi = [edge(Integrator(),gate,GAIN,sg,err(t,n)) for sg in (-1,1)]
        return np.array([val,lo,hi])
    pilot = []
    for j in range(24,35):
        K = 50000*j
        for i in range(15,23):
            N = 50000*i
            for m in range(42,55):
                ratio = m/100
                row = [N,K,ratio]
                for t in (.12,.165):
                    a,b = med(t,N,ratio),med(t,K,ratio)
                    p0 = rows[t]["P0"]
                    center,lo,hi = (K*b-N*a[[0,2,1]])/(K-N)-p0
                    E = rows[t]["P"]-p0
                    score = min(E/2-abs(center-E),lo) if t==.12 else min(abs(E)/2-abs(center-E),-hi)
                    row.extend((center,lo,hi,score))
                pilot.append(row)
    return pilot


def contrast(row,n,k,ratio,fetch):
    """Enclose both medians and propagate intervals with opposite weights."""
    E = row["P"]-row["P0"]
    gate = ratio*np.sqrt(row["P0"])
    info = fetch(row)
    cases = []
    for size in (n,k):
        v = Reference(row,size)
        err = estimate(row,size,*info)["total"]+2*v.error+coupling(row,size)
        data = dict(N=size,loss=err,quad=v.error,drift=coupling(row,size))
        for j,gain in enumerate((0.,GAIN)):
            key = ("ideal","observed")[j]
            data[key] = [edge(v,gate,gain,side,err) for side in (-1,1)]
        cases.append((v,data))
    def interval(key):
        a,b = [np.array(u[1][key]) for u in cases]
        return ((k*b-n*a[::-1])/(k-n)-row["P0"]).tolist()
    ideal,obs = interval("ideal"),interval("observed")
    sign = np.sign(E)
    margin = min(sign*np.array(obs))
    if margin>0:
        # Cover both ends with four one-sided tests per temperature.
        eps = .95*margin*(k-n)/(k+n)
        for v,data in cases:
            tests = []
            for j,side in enumerate((-1,1)):
                cut = np.sqrt(data["observed"][j]+side*eps)
                a,b = events(v,cut,gate,side,GAIN)
                rate = required(a-data["loss"],b+data["loss"])
                demand(rate is not None,"sampling margin")
                tests.append(dict(side=side,cut=cut,good=a,bad=b,shots=rate))
            data["tests"] = tests
            data["shots"] = max(z["shots"] for z in tests)
    return dict(delta=row["delta"],T=row["T"],g=row["g"],N=n,K=k,ratio=ratio,gate=gate,E=E,
                P0=row["P0"],ideal=ideal,observed=obs,margin=margin,
                extra=eps if margin>0 else None,details=[v[1] for v in cases])


def run():
    fetch = inputs()
    selected = []
    for row,n,budget in settings():
        d,t = row["delta"],row["T"]
        if (d==.39 and n!=8000000) or (d==.38 and n not in (850000,2000000)):
            continue
        gate = .04 if d==.39 else (.5 if n==850000 else 2/3)*np.sqrt(row["P0"])
        base = stress(row,n,gate,GAIN)
        demand(abs(base["robust_radius"]/2-budget)<1.e-10,"previous budget")
        val = case(row,n,2*n,gate,fetch,base)
        demand(val["margin"]>0 and val["signs"],"reference event")
        print(d,t,n,val["margin"],flush=True)
        selected.append(dict(**val,old_budget=budget))
    rows = {v["T"]:v for f in FILES[:2] for v in verified(f)["records"]
            if v["L"]==12 and v["delta"]==.38}
    trials = quick(rows,fetch)
    best = []
    tested = []
    for k in range(1200000,1750000,50000):
        part = [v for v in trials if v[1]==k]
        best.append(max(part,key=lambda v:min(v[6],v[10])))
    pairs = [(int(n),int(k),ratio) for n,k,ratio,*_ in best if k in
             (1350000,1400000,1450000,1500000,1550000,1600000)]
    pairs += [(850000,1700000,.5),(700000,1400000,.5)]
    for n,k,ratio in pairs:
        for t in (.12,.165):
            val = contrast(rows[t],n,k,ratio,fetch)
            print(t,n,k,ratio,val["ideal"],val["margin"],
                  [v.get("shots") for v in val["details"]],flush=True)
            tested.append(val)
    demand(all(v["margin"]>0 for v in tested if v["K"]>=1400000 and v["N"]!=700000),
           "pilot confirmation")
    miss = next(v for v in tested if v["N"]==700000 and v["T"]==.12)
    demand(miss["ideal"][-1]<0<miss["E"],"sign reversal in a finite estimator")
    return dict(**provenance(MODULES,[*SOURCE,*FILES]),passed=True,threads=1,
                numpy=np.__version__,scipy=scipy.__version__,limit=LIMIT,order=ORDER,
                cells=CELLS,radius=RADIUS,cutoff=CUTOFF,gain=GAIN,drift=DRIFT,
                previous=selected,pilot=len(trials),best=best,
                columns=["N","K","gate_ratio","early","lo","hi","score",
                         "late","lo","hi","score"],records=tested,
                scope="Conditional analytic TV bounds with double-precision inputs, "
                "coupling drift and gain assumptions. Exploratory pairs, not minimality.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
