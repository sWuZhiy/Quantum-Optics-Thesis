"""Solve the finite-size gated median with Hermite corrections to the quantum bridge."""
import argparse
import math
import os
from pathlib import Path
if __name__=="__main__":
    for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from numpy.polynomial import Polynomial
from scipy.special import ndtr
from ft_tc_descent_bias import (demand,provenance,verified,write,brentq,LABELS,both)
from ft_tc_descent_bias_profiles import OUTPUT, CODE, unpack
from ft_tc_return_size_modes import gauss

MODULES = (*CODE, "descent_bias_readout")
FILE = OUTPUT/"profiles.json"


class Centroid:
    """Use the full anharmonic static action at every size, before and after corrections."""
    def __init__(self,row,n,order=24,end=.4,coarse=False):
        r,fit = unpack(row,coarse)
        self.n,self.m = n,row["m"]
        self.t,self.x = row["T"],row["x"]
        self.p,self.p0 = row["P"],row["P0"]
        self.s = -self.t*self.m/(4*self.x**2*r.deriv(2)(self.x))
        d = r.convert(kind=Polynomial)
        # Expand at the verified numerical maximum to limit loss in R(x*)-R(x).
        self.r = d(Polynomial([self.x,1.]))
        self.r.coef[:2] = 0.
        demand(self.s>0 and self.m>r(0.) and abs(r.deriv()(self.x))<1.e-10,"root")
        self.poly = np.array([v.convert(kind=Polynomial).coef for v in fit]).T
        self.end = end*np.sqrt(self.m)
        self.edges = [0.,self.end]
        widths = (np.sqrt(self.t*self.m/(2*n*(self.m-r(0)))),np.sqrt(self.s/n))
        for y,w in zip((0.,np.sqrt(self.p)),widths):
            self.edges += [z for j in (-12,-8,-4,-2,-1,0,1,2,4,8,12)
                           if 0<(z:=y+j*w)<self.end]
        self.u,self.q = gauss(order)
        self.norm = self.integral(0.)

    def integrate_at(self,cut):
        sd = math.sqrt(self.poly[0,1]/self.n)
        more = [cut+i*sd for i in (-12,-5,0,5,12)]
        edges = np.sort(np.clip(self.edges+more,0,self.end))
        l,h = edges[:-1,None],edges[1:,None]
        y = ((l+h+(h-l)*self.u)/2).ravel()
        x = y*y/self.m
        ell,v,a,b2,b3,b4,b6 = np.polynomial.polynomial.polyval(x,self.poly)
        sd = np.sqrt(v/self.n)
        z = (cut-y)/sd
        w = ((h-l)*self.q/2).ravel()*np.exp(self.n*x*self.r(x-self.x)/self.t+ell)
        return y,w,sd,z,(a,b2,b3*np.sqrt(x),b4,b6)

    def integral(self,cut):
        y,w,sd,z,b = self.integrate_at(cut)
        r = (cut+y)/sd
        gauss_tail = ndtr(-z)+ndtr(-r)
        g = w@gauss_tail
        total = w@both(y,sd,cut,b,self.n)
        return np.array([g,total])

    def pieces(self,cut):
        # Integrate each correction separately to avoid cancellation in a tiny difference.
        y,w,sd,z,b = self.integrate_at(cut)
        r = (cut+y)/sd
        phi = lambda val:np.exp(-.5*val*val)/np.sqrt(2*np.pi)
        dg = (w/sd)@(phi(z)+phi(r))
        a,b2,b3,b4,b6 = b
        skew = lambda s: (s*s-1)*phi(s)
        h3 = lambda s: (s*s-3)*s*phi(s)
        h5 = lambda s: ((s*s-10)*s*s+15)*s*phi(s)
        z0 = w@(a*(ndtr(-z)+ndtr(-r)))/self.n
        z2 = w@(b2*(z*phi(z)+r*phi(r)))/self.n
        z3 = w@(b3*(skew(z)-skew(r)))/np.sqrt(self.n)
        z4 = w@(b4*(h3(z)+h3(r)))/self.n
        z6 = w@(b6*(h5(z)+h5(r)))/self.n
        return dg,np.array([z0,z2,z3,z4,z6])

    def median(self,gate,detail=True):
        accepted = self.integral(gate)
        def root(index):
            return brentq(lambda c:self.integral(c)[index]-accepted[index]/2,gate,.13,
                          xtol=1.e-15,rtol=2.e-15)
        y = root(1)
        result = dict(N=self.n,gate=float(gate),median=y*y,increment=y*y-self.p0,
                      mass=accepted[1]/self.norm[1])
        if detail:
            z = root(0)
            den,values = self.pieces(z)
            _,low = self.pieces(gate)
            delta = 2*z*(values-.5*low)/den
            result.update(gaussian=z*z,components=delta.tolist(),
                          shift=delta.sum(),direct=y*y-z*z)
            demand(abs((y*y-z*z)-delta.sum())<1e-13,"median differentiation")
        return result

    def shots(self,item,epsilon,fail=.00125):
        # Joint union bound over two signs, two temperatures, two sizes.
        accepted = item["mass"]
        budget = 0
        for sign in (-1,1):
            c = math.sqrt(item["median"]+epsilon*sign)
            up = self.integral(c)[1]/self.norm[1]
            down = accepted-up
            demand(0<up<accepted and (down-up)*sign>0,"probability orientation")
            loss = (np.sqrt(up)-np.sqrt(down))**2
            budget = max(budget,math.ceil(math.log(fail)/math.log1p(-loss)))
        return budget


def kernel(row,n,gate,detail=True,**settings):
    a,b = [Centroid(row,k,**settings) for k in (n,2*n)]
    u,v = [z.median(gate,detail) for z in (a,b)]
    E = a.p-a.p0
    hat = 2*v["increment"]-u["increment"]
    out = dict(N=n,gate=float(gate),E=E,ext=hat,error=hat-E,
               relative=abs((hat-E)/E),low=u,high=v)
    if detail:
        out["correction"] = 2*v["shift"]-u["shift"]
        if abs(hat-E)<abs(E)/2:
            # Each pair has deterministic bias < |E|/2 in the fitted model.
            # For the correct sign, allocate the remaining errors conservatively.
            tol = abs(E)*.15
            out["shots"] = [a.shots(u,tol),b.shots(v,tol)]
            out["tolerance"] = tol
    return out

def stress(row,n,gate,gain):
    """Signed margin of two medians under gain errors and probability misspecification."""
    pair = [Centroid(row,k,order=32) for k in (n,2*n)]
    med = [x.median(gate,False)["median"] for x in pair]
    estimate = 2*med[1]-med[0]-row["P0"]
    # Leave 5% for uncertainty in the comparison baseline.
    eps = .95*abs(estimate)/3
    tests = []
    for v,m in zip(pair,med):
        def mass(threshold):
            return v.integral(threshold)[1]/v.norm[1]
        # Good and bad vote envelopes hold even with observation-dependent gains.
        for side in (-1,1):
            c = np.sqrt(m+side*eps)
            demand(c/(1+gain)>gate/(1-gain),"ordered thresholds")
            if side<0:
                a = mass(c/(1-gain))
                b = mass(gate/(1+gain))-a
            else:
                b = mass(c/(1+gain))
                a = mass(gate/(1-gain))-b
            demand(0<a<1 and 0<b<1 and a+b<1,"probabilities")
            tests.append(dict(size=v.n,side=side,good=a,bad=b))
    margin = min((x["good"]-x["bad"])/2 for x in tests)
    def cost(loss):
        out = []
        for x in tests:
            rate = (np.sqrt(x["good"]-loss)-np.sqrt(x["bad"]+loss))**2
            out.append(math.ceil(math.log(.00125)/math.log1p(-rate)))
        return [max(out[:2]),max(out[2:])]
    return dict(N=n,gain=gain,estimate=estimate,epsilon=eps,tests=tests,
                robust_radius=margin,nominal=cost(0.) if margin>0 else None,
                half_radius=cost(margin/2) if margin>0 else None)


def nonnegative(row,n):
    # Polynomial coefficient absolute sums for 0<=x<=.16 and |z|<=10.
    z = Centroid(row,n)
    _,_,a,b,c,d,e = np.sum(abs(z.poly)*.16**np.arange(len(z.poly))[:,None],axis=0)
    factors = np.array([a,b,c*.4,d,e])/n
    factors[2] *= np.sqrt(n)
    lower = 1-factors@np.array([1,101,1030,10603,1154515])
    demand(lower>.9,"effective Hermite window")
    return float(lower)


def process(rows):
    item = rows[-1]
    lower = item["delta"]==.38
    gate = (2/3)*np.sqrt(item["P0"]) if lower else .04
    sizes = ([4,6,8,10,12,13,14,15,16,17,20,25,30,35,40,50,80,100] if lower else
             [20,40,50,60,70,80,90,100,120,150,200,300,400,500,1000])
    scan = []
    for scale in sizes:
        n = scale*100000
        q = kernel(item,n,gate,order=32)
        if lower:
            q["old_gate"] = kernel(item,n,.04,False,order=20)["ext"]
        scan.append(q)
    pick = [1500000,2000000,3000000] if lower else [8000000,10000000]
    cross = []
    for n in pick:
        cases = []
        for row in rows:
            cases.append(kernel(row,n,gate,order=32))
        cases.extend([kernel(item,n,gate,order=40,end=.375),
                      kernel(item,n,gate,order=32,coarse=True)])
        drift = [abs(r["ext"]-cases[2]["ext"]) for r in cases]
        change = [abs(r["correction"]-cases[2]["correction"]) for r in cases]
        demand(max(drift)<1.e-6 and max(change)<1.e-12,"refinement")
        neighbors = [kernel(item,n,gate+j*.01*np.sqrt(item["P0"]),False,order=24)
                     for j in (-1,1)]
        test = [stress(item,n,gate,e) for e in (0.,.0005,.001)]
        cross.append(dict(N=n,grid=cases,drift=drift,shift_drift=change,
                          gain=test,gates=neighbors))
    return dict(delta=item["delta"],T=item["T"],gate=gate,scan=scan,
                lower=nonnegative(item,min(sizes)*100000),compare=cross)


def run():
    data = verified(FILE)
    demand(data["passed"],"source")
    groups = {}
    for r in data["records"]:
        groups.setdefault((r["delta"],r["T"]),[]).append(r)
    out = []
    for key,rows in groups.items():
        demand([r["L"] for r in rows]==[8,10,12],"ordered rings")
        val = process(rows)
        out.append(val)
        print(key,[k["gain"][-1]["robust_radius"] for k in val["compare"]],flush=True)
    return dict(**provenance(MODULES,[FILE]),passed=True,threads=1,records=out,
                numpy=np.__version__,scipy=scipy.__version__,columns=LABELS,
                scope="Numerical profiles through N^-1 in bridge weight. Robust radii require "
                      "the stated extra probability bounds. Not a physical minimum size.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
