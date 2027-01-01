"""Gaussian deconvolution and a blind rejection test for an ideal jump.

The public routines observe() and decision() need no model moments, sign,
spin parameters, candidate jump amplitude, or mixture proportion. Temperature
is used only to specify the independent equilibrium Gaussian at omega=1.
"""
import argparse
from fractions import Fraction
from math import factorial
from pathlib import Path

from ft_tc_crossing_scaling_measure import DEST,JOBS,SCRIPTS,measure
from ft_tc_crossing_fredholm import (
    S,I,ONE,ZERO,pt,pm,mid,upper,lower,exp,demand,scaled,power)
from ft_tc_crossing_scaling import packed
from ft_tc_crossing_scaling_samples import ratio
from ft_tc_upper_join import verified,box
from ft_tc_scale_field import provenance
from ft_tc_global_report import write

FREQUENCY={"rounded":(".65",".50",".75"),"crossing":(".70",".60",".75")}
OUT=DEST/"blind.json"
LEVEL=pt("9.58")
SUB=80
EPS=pt("1e-10")


def interval(x):
    if isinstance(x,I):
        return x
    demand(not isinstance(x,float),"supply an exact decimal or an interval")
    a=Fraction(x)*S
    return I(a.numerator//a.denominator,-(-a.numerator//a.denominator))


def thermal(T):
    demand(T.lo>0,"positive temperature")
    w=exp(-1/T)
    return (1+w)/(2*(1-w))


def gains(k,T):
    v=k*k*thermal(T)/2
    return [exp(v*i*i) for i in (1,2,3)]


def trig(a):
    """Real-axis Taylor bound with double-angle reduction."""
    if a.mag()>128*S:
        return pm(ONE),pm(ONE)
    levels=0
    while a.mag()>S//4:
        a=a/2
        levels+=1
    term=ONE
    co,sn=ONE,ZERO
    for j in range(1,27):
        term=term*a/j
        if j%2:
            sn+=(-1)**(j//2)*term
        else:
            co+=(-1)**(j//2)*term
    err=pm(power(ONE/4,27)/factorial(27))
    co+=err
    sn+=err
    for _ in range(levels):
        co,sn=2*co*co-1,2*co*sn
    return co,sn


def observe(q,k):
    """Input an iterable of physical q values or enclosing intervals.

    Exact decimal strings avoid assumptions about binary input calibration.
    If |k q| > 128 the returned contribution is the interval [-1,1] for
    each harmonic. A wide interval can lead to an inconclusive test.
    """
    k=interval(k)
    demand(k.lo>0,"positive frequency")
    sums=[ZERO]*3
    n=0
    for x in q:
        y=k*interval(x)
        if y.mag()>128*S:
            vals=[pm(ONE)]*3
        else:
            u=trig(y)[0]
            vals=[u,2*u*u-1,4*u*u*u-3*u]
        sums=[s+v for s,v in zip(sums,vals,strict=True)]
        n+=1
    demand(n>0,"empty sample")
    return n,[s/n for s in sums]


def minimum(a,b,c,l,h):
    """Lower numerical bound on a quadratic on one sign-definite interval."""
    demand(l.hi<=h.lo and (l.lo>=0 or h.hi<=0),"fixed sign")
    a,c=lower(a),lower(c)
    b=lower(b) if l.lo>=0 else upper(b)
    vals=[x*(a*x+b)+c for x in (l,h)]
    if a.lo>0 and (2*a*l+b).lo<=0<=(2*a*h+b).hi:
        vals.append(c-b*b/(4*a))
    return I(min(v.lo for v in vals))


def decision(n,means,k,T):
    """A one-sided simultaneous 95% lower confidence bound on every jump fit.

    means[j-1] encloses the empirical mean of cos(j*k*q), for j=1,2,3.
    The caller chooses the frequency before observing any test sample.
    """
    k,T=interval(k),interval(T)
    demand(k.lo>0 and type(n) is int and n>0 and len(means)==3,"readout")
    gain=gains(k,T)
    u,v,w=[z*interval(p) for z,p in zip(gain,means,strict=True)]
    d=(LEVEL/n).sqrt()
    vals=[]
    for l,h,sign in ((-ONE,-ONE/2,-1),(-ONE/2,ZERO,1),(ZERO,ONE,1)):
        # Lower confidence polynomial in c on each sign piece of H(c).
        a=1-u-d*sign*gain[0]
        b=1-2*u+v-d*sign*(2*gain[0]+gain[1])
        c=ONE/2-3*u/4+v/2-w/4-d*(sign*(3*gain[0]/4+gain[1]/2)+gain[2]/4)
        vals.append(minimum(a,b,c,l,h).lo)
    gap=I(min(vals))
    distance=(I(max(0,gap.lo))/(2*k*k)).sqrt()
    return dict(reject=gap.lo>0,**packed(lower=gap,rms=distance,eps=d))


def cosines(step,n):
    """Enclose three cosines at all cell midpoints without interval wrapping."""
    c,s=trig(step/2)
    C,W=trig(step)
    # Keep a point approximation, propagate its Euclidean error in L1 radii.
    u,v=mid(c),mid(s)
    err=c.hi-c.lo+s.hi-s.lo
    out=[]
    for j in range(n):
        x=I(u.lo-err,u.hi+err)
        out.append((x,2*x*x-1,4*x*x*x-3*x))
        a,b=C*u-W*v,W*u+C*v
        err+=a.hi-a.lo+b.hi-b.lo
        u,v=mid(a),mid(b)
    demand(err<scaled("1e-30"),"rotating phase drift")
    return out


def rows(env,tau,k,gain):
    out=[]
    delta=1/(tau*env.d)
    for terms in cosines(k*delta,len(env.diff)):
        u,v,w=[t*h for t,h in zip(terms,gain,strict=True)]
        a=1-u
        b=1-2*u+v
        c=ONE/2-3*u/4+v/2-w/4
        out.append((a.lo,b.lo*SUB,b.hi*SUB,c.lo*SUB**2))
    return out


def at(i,env,tau,k,gain,table):
    """Integral lower bound of a deconvolved score at c=i/SUB."""
    total=0
    for (a,b,z,d),r,g in zip(table,env.density,env.diff,strict=True):
        y=(a*i+(b if i>=0 else z))*i+d
        total+=y*(r if y<0 else r-g)
    out=I(total//(S*SUB**2*env.d))
    c=ONE*i/SUB
    a=I((3*ONE/4+2*c+c*c).mag())*gain[0]
    b=I((ONE/2+c).mag())*gain[1]
    d=gain[2]/4
    H=a+b+d
    # Taylor for the full lower density, Lipschitz for the upper-lower gap.
    v=k/(tau*env.d)
    price=v*v*(a+4*b+9*d)*env.lo[0]/24+v*(a+2*b+3*d)*(env.hi[0]-env.lo[0])/4
    tail=I(max(0,(H-ONE/2-c-c*c).hi))*env.err[0]
    bound=lower(out-price-tail)
    demand(bound.lo>0,"unknown score sign")
    return lower(bound/env.high[0]),upper(H)


def jump(env,meta,tau,T):
    """What a two-moment fit after Gaussian subtraction would report."""
    n=meta["N"]
    g=box(meta["g"])
    b=thermal(T)
    u=ratio(env,1)/(tau*tau)
    v=ratio(env,2)/power(tau,4)
    v2=u-b
    v4=v-6*b*u+3*b*b
    demand(v2.lo>0,"resolved excess variance")
    # Non-negative hidden square and |M| <= sqrt(2N)*g.
    amp=v4/v2
    amp=I(max(v2.lo,amp.lo),min((2*n*g*g).hi,amp.hi))
    p=v2/amp
    p=I(p.lo,min(S,p.hi))
    return packed(background=b,observed_second=u,observed_fourth=v,
                  hidden_second=v2,hidden_fourth=v4,
                  amplitude_square=amp,apparent_P=amp/(2*n),apparent_weight=p)


def audit(env,meta,k):
    T,tau=box(meta["T"]),box(meta["tau"])
    gain=gains(k,T)
    table=rows(env,tau,k,gain)
    vals=[at(i,env,tau,k,gain,table) for i in range(-SUB,SUB+1)]
    score=ONE*10
    ratio_min=ONE*10
    # The unobserved true curvature in c lies in [0,4].
    for (l,v),(h,w) in zip(vals,vals[1:]):
        y=lower(I(min(l.lo,h.lo))-ONE/(2*SUB*SUB))
        z=lower(y/I(max(v.hi,w.hi)))
        if y.lo<score.lo:
            score=y
        if z.lo<ratio_min.lo:
            ratio_min=z
    demand(ratio_min.lo>0 and exp(LEVEL/2).lo>120*S,"normalized confidence")
    # The sample power is for exact averages. Reserve additional precision
    # for the interval implementation by checking the positive slack.
    n=-(-(39/(ratio_min*ratio_min)).hi//S)
    eps=(LEVEL/n).sqrt()
    slack=lower(ratio_min-2*eps)
    demand(slack.lo>scaled("1e-8"),"margin")
    return dict(shots=n,fit=jump(env,meta,tau,T),
                **packed(frequency=k,score=score,normalized=ratio_min,
                         rms=(score/(2*k*k)).sqrt(),eps=eps,slack=slack))


def run():
    items=[]
    files=[]
    for name in ("rounded","crossing"):
        path=DEST/(name+".json")
        files.append(path)
        ref=verified(path)
        for spec,row,frequency in zip(JOBS[name],ref["rows"],FREQUENCY[name],strict=True):
            N,t,d,slots,cap,_=spec
            point=(".04482",".16",".427") if t is None else None
            env,meta=measure(N,t,d,slots,cap,point)
            demand(all(row["cold"][key]==value for key,value in meta.items()),
                   "replayed quadrature metadata")
            out=audit(env,meta,pt(frequency))
            items.append(dict(kind=name,N=N,t=t,**out))
            print(name,N,"score",float(out["score"][0]),"rms",
                  float(out["rms"][0]),"n",out["shots"],flush=True)
    return dict(**provenance((*SCRIPTS,"crossing_scaling_blind"),files),
                steps=2*SUB,passed=True,rows=items,
                scope="One preselected cold setting, temperature and frequency. "
                      "Blind, simultaneous confidence bound over all amplitudes "
                      "and weights of the three-location model. Power assumes the "
                      "stated Gibbs law and exact empirical harmonics. No claim "
                      "about arbitrary intraphase widths or unknown Gaussian noise.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=OUT)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run())
