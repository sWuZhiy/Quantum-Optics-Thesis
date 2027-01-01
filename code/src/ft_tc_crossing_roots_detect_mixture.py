"""A local Fourier estimate for the one-shot calorimetry protocol.

A positive mixture of Gaussian characteristic functions approximates the
energy characteristic function at low Fourier frequencies. The residual
is proved from the closed insertion paths and static chain moments.
"""
import argparse
from pathlib import Path

from ft_tc_crossing_roots_detect_fourier import (
    I,S,ZERO,ONE,D,G,K0,X,H0,H1,TR,FAR,MLOW,SLOPE,NEAR2,FILES,OUT,HERE,
    Static,outer,scaled,pt,fmt,power,demand,lower,upper,mid,load,write,provenance,
    prove,verified,box,expminus,encode,reference,ln,thermal_requirement,DESIGN,
    accepted,prepare,PI,J,CENTER,HALF,L,A,B,T0,MU,FLOOR,FIRST,MARGIN,
    SCALE,SHIFT,LAST,SOURCE,blocks,pressure)
from ft_tc_crossing_roots_detect_cubic import gaussians
from ft_tc_crossing_roots_response import sinh

LOW=LAST
HIGH=5480000000000
TIME=pt(".000020")
WIDTH=pt("7200")
LOSS=pt("0.0281")
HOT=pt("2.30e-9")
COLD=pt("1e-7")
ACCEPT_H=pt(".0015")
ACCEPT_C=pt(".01555")
COLD_SLOPE=pt(".01540")
TOL=pt(".05")
DEPS=(*SOURCE,"crossing_roots_detect_mixture")


def moments():
    """A uniform block variance per site. Third absolute moments use the span."""
    bound=ZERO
    for left in (-1,1):
        for length,right,var,third,fourth in blocks(left):
            span=2*((J+D/2)*length+J)
            value=(HALF*span).exp()*var/length
            bound=I(max(bound.hi,value.hi))
    demand(bound.hi<=LOSS.lo,"variance upper bound "+str(bound.pair()))
    length=L
    rad=2*((J+D/2)*length+J)
    # Compare each centered factor with its Gaussian, relative to that Gaussian.
    spatial=LOSS*(rad/6+LOSS*length*TIME/8)*(LOSS*length*TIME*TIME/2).exp()
    x=CENTER-HALF
    ordered=1/(3*x*x*x*(1-TIME/x))
    demand(TIME.hi<T0.lo and x.lo>TIME.hi,"time radius")
    return dict(variance=bound,space=upper(spatial),insert=upper(ordered),
                remainder=upper(spatial+ordered))


def atypical(model,raw,cold):
    """An exponentially small large-flip tail at every n >= LOW."""
    a=raw["well"]
    b=1/raw["T"]
    d=a["energy"]
    demand((b-CENTER).mag()<=HALF.lo and d.sign() and (d.hi<0)==cold,"winning phase")
    mu=COLD if cold else HOT
    theta=ACCEPT_C if cold else ACCEPT_H
    om=(-2*mu).exp()
    demand((K0*om).lo>=MLOW.hi,"outer floor")
    free=2*sinh(b/2)/b
    nl,_,sl,_=gaussians(a,LOW,b)
    # Bound the normalization by retaining the winning core.
    static=sl if cold else nl
    rate=(mu-TIME*TIME/(2*b*b))*theta
    wide=TR*(H1-H0+1/(LOW*b*SLOPE))
    w=2*(LOW*b/PI).sqrt()
    if cold:
        floor=lower(upper(d)-mu*COLD_SLOPE/b)
        f=Static(model,raw["T"],a["x"])
        row=f.level(om,floor,ZERO,ZERO)[0]
        leaves=prove(row,ZERO,X,1)
        # Lower rounded floor may cost one unit in the last place.
        rate-=b*(upper(d)-floor)
        extra=free*w*(NEAR2*H0+wide)/static
        prices=dict(floor=floor,leaves=leaves)
    else:
        # The same normal well still wins at the tiny positive perturbation.
        dk=K0*(1-om)
        p=lower(pt(".94")*a["p"]-dk)
        q=lower(d-dk*(a["x"]+a["w"]))
        split=lower(a["gap"]-dk*X)
        floor=I(min(q.lo,split.lo,(FAR-MARGIN).lo))
        demand(p.lo>0 and (b*LOW*floor).lo>S,"normal gap "+str(floor.pair()))
        upper_spin=NEAR2/p.sqrt()+w*(NEAR2*H0+wide)*expminus(b*LOW*floor)
        extra=free*upper_spin/static
        prices=dict(p=p,shifted=q,between=split,floor=floor)
    demand((LOW*rate).lo>S,"tilted tail rate")
    mass=upper(extra*expminus(LOW*rate))
    bulk=A-(A+B)/(L+1)
    variance=lower(bulk-(A+B)/LOW-theta*((3*A+B)/2+1/(b*b)))
    demand(variance.lo>0,"Gaussian widths")
    return dict(theta=theta,mu=mu,price=prices,rate=lower(rate),
                correction=upper(extra),bad=mass,variance=variance)


def bounds(model,raw,mom):
    # Reuse the six-temperature Fourier estimate for |time| >= TIME.
    rough=[pressure(model,1/r["T"]) for r in raw]
    data=[atypical(model,r,index==0) for index,r in enumerate(raw)]
    v=lower(sum(j["variance"] for j in data))
    z=lower(sum(j["damping"] for j in rough))
    gap=I(min(v.lo,z.lo))
    bad=upper(sum(j["bad"] for j in data))
    k=2*mom["remainder"]
    cost=lower(v/2-k*TIME)
    demand(cost.lo>0,"Gaussian comparison")
    return dict(global_rate=z,variance=v,tail_rate=gap,atypical=bad,
                coef=k,quadratic=cost,parts=data,outer=rough)


def erf(x):
    """Two-sided standard-normal probability by bracketing Taylor sums."""
    demand(0<=x.lo<=x.hi<=3*S,"Gaussian radius")
    u=x*x/2
    p=ONE
    total=ONE
    for i in range(1,33):
        p=-u*p/i
        total+=p/(2*i+1)
    return (2/PI).sqrt()*x*I((total-u*p/(33*67)).lo,total.hi)


def anti(work,bound):
    a=work["q"]/20
    v=bound["variance"]
    radii=[upper((a*n+WIDTH)/(v*n).sqrt()) for n in (LOW,HIGH)]
    radius=I(max(x.hi for x in radii))
    center=upper(erf(radius))
    # Density errors integrated against the absolute sinc kernel.
    low=bound["coef"]/(2*bound["quadratic"]*(PI*bound["quadratic"]*LOW).sqrt())
    rare=2/PI*TIME*(a*HIGH+WIDTH)*bound["atypical"]
    u=LOW*TIME*TIME*bound["tail_rate"]
    middle=4/PI*expminus(u/2)/u
    t=T0*SCALE
    tail=4/PI*expminus(t*t/2)/(t*t)
    loss=expminus(WIDTH*WIDTH/(2*SCALE*SCALE))
    success=upper((center+low+rare+middle+tail)/(1-loss))
    return dict(first=LOW,last=HIGH,success=success,radii=radii,center=center,
                low=low,rare=rare,middle=middle,tail=tail,loss=loss)


TILT=pt("3.9e-6")


def weighted_gaussian(a):
    """Sup of integral exp(-a y) 1[y>=0] dN(m,1), all real centers."""
    demand(a.lo>S and a.hi<3*S,"tilt")
    m=ZERO
    normalizer=(2*PI).sqrt()
    for i in range(1,101):
        z=pt(".01")*i
        density=(-z*z/2).exp()/normalizer
        f=(a*a/2-a*z).exp()*(1-erf(a-z))/2
        if (density-a*f).lo<=0:
            break
        m=z
    demand(m.lo>0,"mode location")
    return m,upper((-m*m/2).exp()/(a*normalizer))


def multiplier(b,z,n):
    v=b["variance"]
    lam=b["quadratic"]
    t=T0*SCALE
    s=n*TIME*TIME*b["tail_rate"]
    # Uniform error of the Gaussian-smoothed density after the mixture.
    low=b["coef"]/(2*lam*lam*n)
    rare=TIME*b["atypical"]
    middle=2*TIME*expminus(s/2)/s
    tail=2*T0*expminus(t*t/2)/(t*t)
    cost=upper((low+rare+middle+tail)/PI)
    a=z*(n*v).sqrt()
    tmin,pmax=weighted_gaussian(a)
    u=WIDTH/SCALE-z*SCALE
    demand(u.lo>0 and n>=LOW,"smoothing region")
    loss=expminus(u*u/2)
    out=upper((WIDTH*z).exp()*(pmax+cost/z)/(1-loss))
    return dict(cost=cost,gaussian=pmax,radius=a,mode_lower=tmin,factor=out)


def success(work,records,n):
    risk=ZERO
    groups=[]
    for i,data in enumerate(work):
        info=accepted(data,n)
        z=data["z"]
        items=[] if i==0 else [multiplier(t,z,n) for t in records[1:]]
        factors=[ONE,ONE] if i==0 else [x["factor"] for x in items]
        odds=[upper(h*expminus(n*z*t)) for t,h in zip(info["excess"],factors)]
        risk+=sum(odds)+sum(info["signal"])
        groups.append(dict(odds=odds,multipliers=items,signal=info["signal"],
                           excess=info["excess"],heat=info["heat_ratio"],
                           occupation=info["photon_ratio"]))
    return dict(n=n,risks=groups,total=upper(risk))


def experiment(model,s=TILT):
    fields=list(DESIGN["exit"])
    fields[2]=s.pair()[0]
    return [prepare(model,"entry",DESIGN["entry"]),prepare(model,"exit",fields)]


TOP=6400000000000


def run():
    older=verified(OUT/"fourier.json")
    demand(older["necessary"]["last"]==LOW and
           scaled(older["necessary"]["bounds"]["success"][1])<scaled(".95"),
           "missing smaller sizes")
    m=moments()
    model=load(HERE/"nodes.json.gz")
    trials=experiment(model)
    rec=[bounds(model,v,m) for v in trials[1]["tasks"][:3]]
    need=anti(trials[1],rec[0])
    wins=success(trials,rec,TOP)
    demand(need["success"].hi<scaled(".95") and wins["total"].hi<TOL.lo,
           "one-shot bounds")
    print(HIGH,TOP,need["success"].pair()[1][:14],wins["total"].pair()[1][:14])
    controls=dict(sigma=SCALE,margin=WIDTH,near=TIME,hot=HOT,cold=COLD,
                  prob_h=ACCEPT_H,prob_c=ACCEPT_C,cost=COLD_SLOPE,z=TILT)
    files=(*FILES,OUT/"cubic.json",OUT/"fourier.json")
    return dict(**provenance(DEPS,files),passed=True,delta=D.pair(),g=G.pair(),
                constants=encode(controls),moments=encode(m),frequencies=encode(rec),
                necessary=encode(need),sufficient=encode(wins),n_minimum=HIGH+1,
                scope="One independent energy reading and a separate quadrature "
                "measurement per temperature, second joint protocol. No N through "
                "the necessary endpoint is sufficient. All N at or above the "
                "sufficient size work. No monotonicity is presumed in between.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
