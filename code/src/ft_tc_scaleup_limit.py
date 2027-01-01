"""Joint thermal/size limit of normal-to-superradiant coexistence.

No large-N saddle replacement inside the crossover integral. This routine
evaluates the limiting functions, not finite-N correction bounds.
"""
import argparse
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import roots_legendre

from ft_tc_global_report import write
from ft_tc_scale_field import provenance
from ft_tc_open_trace import demand
from ft_tc_upper_join import verified


def shape(r,k):
    """k=None is a transverse crossing; k>0 is the turning temperature."""
    if k is None:
        return 1.,-r
    return 1-r,k*((1-r)**2-1)


def obs(y,r,k):
    return y if k is None else y*((1+k)*(1-r)-y)/k


def infinite(r,k):
    w,c=shape(r,k)
    y=(2*w+np.sqrt(w*w-3*c))/3
    demand(c<0 and y>0,"hot well")
    return np.array([y,obs(y,r,k)])


def density(q,r,k):
    w,c=shape(r,k)
    y=q*q
    return y*((y-w)**2+c)


def rules(degree):
    z,weights=roots_legendre(degree)
    parts=np.array([0.,.02,.07,.18,.45,.65,.8,.95,.985,1.,1.015,1.05,1.18,1.35,1.8,2.4])
    a,b=parts[:-1,None],parts[1:,None]
    return ((a+b+(b-a)*z)/2).ravel(),((b-a)*weights/2).ravel()


def measure(grid,a,r,k):
    q,weights=grid
    l=-a*density(q,r,k)
    v=weights*np.exp(l-l.max())
    v/=v.sum()
    y=q*q
    return np.array([v@y,v@obs(y,r,k)])


def adaptive(a,r,k):
    # Separate quadrature over an unbounded domain for a numerical cross-check.
    def integ(fn):
        return sum(quad(lambda q:fn(q*q)*np.exp(-a*density(q,r,k)),
                        l,u,epsabs=2e-13,epsrel=2e-13)[0] for l,u in
                   ((0,.5),(.5,1.),(1.,1.6),(1.6,np.inf)))
    return np.array([integ(lambda y:y),integ(lambda y:obs(y,r,k))])/integ(lambda y:1.)


def entry(k,bias):
    upper=.15 if k is None else .03
    r=brentq(lambda r:max(abs(infinite(r,k)-1))-bias,.00001,upper,xtol=1e-15)
    g=np.log(39)/(r if k is None else 2*k*r)
    rows=[]
    for n in (16,32,56):
        grid=rules(n)
        def both(a):
            return measure(grid,a,r,k)-measure(grid,a,-r,k)
        def err(a):
            return max(abs(both(a)-1))-.05
        a=brentq(err,g/3,4*g,xtol=1e-10)
        rows.append(dict(order=n,a=a,ratio=both(a).tolist()))
    agree=adaptive(a,r,k)-adaptive(a,-r,k)
    demand(max(abs(agree-both(a)))<1e-9 and abs(a/rows[-2]["a"]-1)<1e-8,"convergence")
    checks=np.geomspace(.2*g,6*g,100)
    demand(np.all([err(u)>0 if u<a else err(u)<=0 for u in checks]),"check the observed crossing")
    return dict(k=k,bias=bias,r=r,infinite=infinite(r,k).tolist(),two_state=g,grids=rows,
                adaptive=agree.tolist(),samples=[[u,*both(u)] for u in checks])


def run(folder):
    path=folder/"field"/"fold.json"
    f=verified(path)
    def mid(key):
        return sum(map(float,f["constants"][key]))/2
    k=mid("B_first")/(mid("B_cont")-mid("B_first"))
    demand(.31<k<.32 and f["passed"],"turning point constants")
    cases=[entry(v,b) for v in (None,k) for b in (.01,.02,.04)]
    return dict(**provenance(("scaleup_limit","global_report","scale_field","open_trace",
                             "upper_join"),[path]),passed=True,k=k,cases=cases,
                scope="Finite-size scaling functions, no bound for a specified finite spin count.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
