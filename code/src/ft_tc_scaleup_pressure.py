"""Finite-field pressure barriers from positive spatial transfer traces.

Unlike field Taylor coefficients of the log, all coefficients of each
thermal TRACE are nonnegative. A polynomial vanishing near the second
eigenvalue accelerates both sides without a spectral fit assumption.
"""
import argparse
from functools import lru_cache
import json
from math import factorial
from pathlib import Path

from ft_tc_enclosure import I, S, fmt, ONE, ZERO
from ft_tc_deep_bound import spin_zero
from ft_tc_global_report import write, sha
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, box, pm, power, provenance
from ft_tc_scale_series import mid
from ft_tc_scaleup_trace import BASE, JOBS, DEPTH
from ft_tc_strong_size_kernel import lo,hi
from ft_tc_upper_join import verified

CODE=("scaleup_pressure","scaleup_trace","scaleup_launch","deep_trace","global_report",
      "scale_field","enclosure","scale_series","open_trace","strong_size_kernel","upper_join")
DELTA=point(".3")
TEMP=point(".1744405458")
NEAR=point(".45")
FAR=point("2.56")
LENGTHS=(6,8,9,10,11)


def load(folder,n):
    p=folder/f"3-{n}"/"trace.json"
    j=p.with_name("status.json")
    rec=verified(p)
    status=json.loads(j.read_bytes())
    demand(status["exit"]==0 and status["phase"]=="complete" and status["hash"]==sha(p)
           and status["sha256"]==rec["hashes"]["code/src/ft_tc_scaleup_trace.py"],"worker")
    k=JOBS["0.3",n]
    demand((rec["n"],rec["delta"],rec["order"],rec["degree"],rec["base"],rec["scale_digits"])
           ==(n,"0.3",k,220,BASE,60),"trace metadata")
    table=[[I(a,b) for a,b in row] for row in rec["values"]]
    demand(len(table)==221 and all(len(v)==k+1 for v in table) and
           all(q.hi-q.lo<=1 for row in table for q in row),"trace dimensions")
    demand(table[0][0].lo==table[0][0].hi==S*2**n and not table[1][0].mag() and
           not (table[2][0]-point(".0625")*(1<<n)*n).sign() and
           not (table[2][1]-n*(1<<(n-2))).sign(),"thermal trace moments")
    return table,[p,j]


def thermal(table,n,beta,lam,rho):
    # Power trace through p=220. At |h|=1 or 1.6 the absolute row bound
    # times beta is <=57, so the omitted coefficient is <1e-30.
    demand(DEPTH==220 and beta.hi<=6*S and beta.lo>=5*S and
           2**12*57**221*10**30<factorial(221),"beta range")
    y=table[-1]
    for k in range(DEPTH,0,-1):
        y=[z+beta*j/k for z,j in zip(table[k-1],y,strict=True)]
    norm=power(lam,n)
    y=[(z+pm(point("1e-30")))/norm for z in y]
    z0=1+power(rho,n)
    demand(not (y[0]-z0).sign() and all(z.hi>=0 for z in y),"classical check")
    y=[I(max(z.lo,0),z.hi) for z in y]
    y[0]=z0
    j=len(y)
    cut=FAR if n==6 else NEAR
    a=n*beta/2
    ratio=cut*a*a/((2*j+1)*(2*j+2))
    demand(ratio.hi<S,"positive field series")
    rem=power(a,2*j)*(1<<n)/factorial(2*j)/(1-ratio)
    y.append(I(0,rem.hi))
    return y


def evaluate(co,x):
    v=ZERO
    for a in reversed(co):
        v=a+v*x
    return v


def shift(co,z):
    """Coefficients at x=z+y."""
    a=list(co)
    for first in range(len(a)-2,-1,-1):
        for j in range(first,len(a)-1):
            a[j]+=z*a[j+1]
    return a


def positive(co,l,r,depth=0):
    """Validate the polynomial on [l,r] or fail; first argument is in x."""
    demand(l.hi<r.lo and depth<=38,"subdivision")
    poly=shift(co,l) if l.lo else co
    dx=I(0,(r-l).hi)
    def recurse(line,width,level):
        # Resolve an endpoint root only after cancelling it exactly.
        low=line[-1].lo
        for a in reversed(line[:-1]):
            low=a.lo+min(0,low)*width.hi//S
        if low>0:return 1
        demand(line[0].hi>0 and level<38,"pressure inequality not established")
        half=width/2
        return recurse(line,half,level+1)+recurse(shift(line,half),half,level+1)
    return recurse(poly,I(dx.hi),depth)


class Pressure:
    def __init__(self,tables,t,slope):
        self.t=t
        b=self.beta=1/t
        a,v=[(b*(point(".2")+s*DELTA/2)).exp() for s in (1,-1)]
        disc=((a-v)*(a-v)+4*(-2*b/5).exp()).sqrt()
        self.lam=(a+v+disc)/2
        self.r=(a+v-disc)/(2*self.lam)
        self.s=slope
        self.W={n:thermal(row,n,b,self.lam,self.r) for n,row in tables.items()}
        demand(self.r.lo>0 and slope.lo>=0 and (self.r+NEAR*self.s).hi<S,"deflator")

    def trial(self,x,m,upper):
        # Rayleigh quotient Tr Y^9(Y-c)^2 / Tr Y^8(Y-c)^2.
        demand(0<x.lo<=x.hi<=NEAR.hi,"trial range")
        c=self.r+self.s*x
        w={n:evaluate(self.W[n],x) for n in (8,9,10,11)}
        z=[w[j+2]-2*c*w[j+1]+c*c*w[j] for j in (8,9)]
        demand(z[0].lo>0 and (z[1]-z[0]*((m*x-upper)*self.beta).exp()).lo>0,
               "trial does not certify upper bound")

    def polynomial(self,m,lower,far):
        # Y=exp(beta*(m*x-lower)). Compare either Y^6 with W6
        # or Y^9(Y-c)^2 with Tr K^9(K-c)^2, with K normalized.
        def line(n):
            a=[(-n*self.beta*lower).exp()]
            for j in range(1,len(self.W[n])):
                a.append(a[-1]*(n*self.beta*m)/j)
            return [v-z for v,z in zip(a,self.W[n],strict=True)]
        if far:
            return line(6)
        a,b,c=map(line,(11,10,9))
        j=len(a)
        rate=self.beta*m
        # Beyond j-1 the positive n=11 series dominates both dropped
        # negative n=10 terms. Index times (10/11)^index decreases.
        demand(j>11 and (2*power(10*ONE/11,j)*
               (self.beta*lower).exp()*(self.r+self.s*j/(10*rate))).hi<S,"series sign")
        z=a+[ZERO,ZERO]
        for k in range(j):
            z[k]+=self.r*self.r*c[k]-2*self.r*b[k]
            z[k+1]+=2*self.r*self.s*c[k]-2*self.s*b[k]
            z[k+2]+=self.s*self.s*c[k]
        if not lower.mag():
            demand(not z[0].sign(),"exact normal-state cancellation")
            return z[1:]
        return z

    def floor(self,m,lower,left=ZERO,right=NEAR,far=True):
        demand(m.lo>0 and left.lo>=0 and right.hi<=NEAR.hi and
               (self.r+self.s*NEAR).hi<(-self.beta*lower).exp().lo,"monotone domain")
        a=positive(self.polynomial(m,lower,False),left,right)
        if far:
            demand(right.lo==NEAR.hi and lower.hi<=S//100 and m.lo>=point(".22").hi,
                   "outer parameters")
            a+=positive(self.polynomial(m,lower,True),NEAR,FAR)
        return a


def quantile(v):
    return point(format(float(v),".17f"))


def suggest(p,m=None):
    """A floating guess only. The inequalities are rechecked using intervals."""
    import math
    from scipy.optimize import minimize_scalar
    r,s,b=p.r.lo/S,p.s.lo/S,p.beta.lo/S
    weights={n:[v.lo/S for v in row] for n,row in p.W.items()}
    def score(x):
        c=r+s*x
        w={}
        for n in (8,9,10,11):
            v=0.
            for a in reversed(weights[n]):
                v=v*x+a
            w[n]=v
        y=[w[i+2]-2*c*w[i+1]+c*c*w[i] for i in (8,9)]
        a=-math.log(y[1]/y[0])/b
        return a/x if m is None else a+(m.lo+m.hi)*x/(2*S)
    z=minimize_scalar(score,bounds=(.156,.22),method="bounded",options={"xatol":1e-14})
    return quantile(z.x),quantile(z.fun)


@lru_cache(None)
def load_all(folder):
    return {n:load(folder,n)[0] for n in LENGTHS}


@lru_cache(None)
def get_pressure(folder,time):
    tables=load_all(folder)
    return Pressure(tables,point(time),point(".513"))


def state(folder,t):
    demand(t.lo==t.hi,"use one exact temperature")
    return get_pressure(folder,fmt(t.lo))


def coex(folder,width,xwidth,s):
    """Bracket every possible nonzero minimizer, and its energy jump."""
    p=state(folder,TEMP)
    x,minus_m=suggest(p)
    M=-minus_m+pm(width)
    xx=x+pm(xwidth)
    p.trial(x,lo(M),ZERO)
    checks=[p.floor(hi(M),ZERO),p.floor(lo(M),ZERO,ZERO,lo(xx),False),
            p.floor(lo(M),ZERO,hi(xx))]
    # At fixed x in that box, concavity of the undeformed spin free energy
    # gives opposite one-sided heat inequalities from the two lower floors.
    cv=spin_zero(TEMP+pm(s),DELTA)[1]*TEMP/(TEMP-s)
    vals=[]
    for j in (-1,1):
        side=state(folder,TEMP+j*s)
        _,fl=suggest(side,M)
        bound=lo(fl-2*width*x-point("2e-12"))
        checks.append(side.floor(lo(M),bound,lo(xx),hi(xx),False))
        vals.append((-j)*(TEMP*bound/s-cv*s/2))
    Q=I(vals[0].lo,vals[1].hi)
    demand(Q.lo>0,"latent heat sign")
    return dict(M=M.pair(),x=xx.pair(),P=(M*xx).pair(),Q=Q.pair(),
                g=(1/(4*M.sqrt())).pair(),T=TEMP.pair(),partitions=checks,
                error_M=fmt(width.lo),error_x=fmt(xwidth.lo),s=fmt(s.lo),cv=cv.pair())


def free_pair(folder,t,m,slack):
    """Cold and hot ensembles use the same certified lower polynomial."""
    c=state(folder,t)
    x,trial=suggest(c,m)
    if trial.lo>0:
        cells=c.floor(lo(m),ZERO)
        return ZERO,ZERO,cells
    u=hi(trial+slack)
    l=lo(trial-slack)
    demand(u.hi<0,"ordered trial")
    c.trial(x,hi(m),u)
    cells=c.floor(lo(m),l)
    return l,u,cells


def enclosure(folder,ref,tau,st,sw,slack):
    M,P,Q=map(box,(ref["M"],ref["P"],ref["Q"]))
    out=[]
    for j in (-1,1):
        t=TEMP+j*tau
        cv=spin_zero(t+pm(st),DELTA)[1]*t/(t-st)
        center=free_pair(folder,t,M,slack)
        beta=[free_pair(folder,t+i*st,M,slack) for i in (-1,1)]
        omega=[free_pair(folder,t,(1+i*sw)*M,slack) for i in (-1,1)]
        # Intervals for thermodynamic limits of the secant bounds before
        # the common finite-N price per temperature/frequency point.
        l,u,_=center
        e0=l+t*(beta[0][0]-u)/st-cv*st/2
        e1=u+t*(u-beta[1][0])/st+cv*st/2
        n0=(omega[1][0]-u)/sw
        n1=(u-omega[0][0])/sw
        def pair(z):
            return [fmt(z[0].lo),fmt(z[1].hi),z[2]]
        # Center lower correction enters the lower heat bound with positive
        # coefficient here; overpay one additional pressure error if needed.
        out.append(dict(T=t.pair(),cv=cv.pair(),F=pair(center),
                        sides=list(map(pair,beta+omega)),P=I(n0.lo,n1.hi).pair(),
                        Q=I(e0.lo,e1.hi).pair()))
    photons=box(out[1]["P"])-box(out[0]["P"])
    heat=box(out[1]["Q"])-box(out[0]["Q"])
    return dict(tau=fmt(tau.lo),step_T=fmt(st.lo),step_w=fmt(sw.lo),slack=fmt(slack.lo),
                panels=out,photons=photons.pair(),heat=heat.pair(),P0=(photons/P).pair(),
                Q0=(heat/Q).pair())


def resource(ref,z,N,price=None):
    # A single envelope for all N' >= N, including the log(sqrt(N')).
    tmax=TEMP+point(z["tau"])+point(z["step_T"])
    sw,st=point(z["step_w"]),point(z["step_T"])
    demand(tmax.hi<point(".18").lo and sw.hi<point(".001").lo and N>=10**6 and
           box(ref["M"]).hi<S//4,"normalization")
    if price is None:
        m=next(k*ONE/20 for k in range(1,500) if (k*ONE/10).exp().lo>=N*S)
        price=hi((point(".501")+tmax*m)/N)
    y=box(z["photons"])+pm(2*price/sw+ONE/N)
    u=box(z["heat"])+pm(2*price*(1+tmax/st))
    a=y/box(ref["P"])
    b=u/box(ref["Q"])
    ok=max((a-1).mag(),(b-1).mag())<=point(".05").lo
    return dict(N=N,F_error=fmt(price.hi),Y=y.pair(),U=u.pair(),Y_frac=a.pair(),U_frac=b.pair(),passed=ok)


def budget(ref,z):
    if max((box(z["P0"])-1).mag(),(box(z["Q0"])-1).mag())>=S//20:
        return None
    l,r=0,10**6
    while not resource(ref,z,r*10**5)["passed"]:
        r*=2
    while l+1<r:
        m=(l+r)//2
        if resource(ref,z,m*10**5)["passed"]:
            r=m
        else:
            l=m
    return resource(ref,z,r*10**5)
