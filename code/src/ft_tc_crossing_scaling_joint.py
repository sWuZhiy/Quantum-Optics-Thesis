"""Use the same b-bit intensity histogram for two simultaneous claims.

Joint null: U >= 1-target/3 OR a three-location displacement with a known
independent thermal Gaussian.  The input samples must be IID.  All choices,
including sample size, are fixed in advance.  No moments, chain parameters
or candidate jump are supplied to classify().
"""
import argparse
from pathlib import Path

from ft_tc_crossing_fredholm import (
    I,ONE,ZERO,S,pt,power,exp,scaled,lower,upper,demand)
from ft_tc_crossing_scaling import packed
from ft_tc_crossing_scaling_measure import (
    SCRIPTS,JOBS,DEST,measure)
from ft_tc_crossing_scaling_blind import (
    OUT as BLIND,gains,trig,LEVEL,interval)
from ft_tc_crossing_scaling_clip import (
    OUT as CLIPPED,COUNT,score,detect,budget,radius,LOG_NULL)
from ft_tc_upper_join import verified,box
from ft_tc_scale_field import provenance
from ft_tc_global_report import write

LOG_SIGN=pt("8.50")
LOG_FREQ=pt("6.25")
LOG_TAIL=pt("4.40")
MESH=256
RESERVE=pt("1e-12")
OUT=DEST/"joint.json"


def quantized(hist,bits,cap,k):
    """Mean cosines at bin centers, assigning zero to saturated samples."""
    demand(type(bits) is int and 1<=bits<=24,"bit depth")
    B=(1<<bits)-1
    sums=[ZERO]*3
    n=m1=m2=over=0
    for code,count in hist.items():
        demand(type(code) is int and 0<=code<=B and type(count) is int
               and count>=0,"invalid histogram")
        n+=count
        m1+=code*count
        m2+=code**2*count
        if code==B:
            over+=count
            continue
        u=trig(k*(cap*(2*code+1)/(2*B)).sqrt())[0]
        values=(u,2*u*u-1,4*u*u*u-3*u)
        sums=[s+count*v for s,v in zip(sums,values,strict=True)]
    demand(n>0,"empty histogram")
    return n,m1,m2,over,[s/n for s in sums]


def coefficients(k,T):
    v=gains(k,T)
    demand(v[-1].hi<=4*S,"choose a smaller k")
    return v


def bin_error(bits,cap,k):
    return 9*k*k*cap/(4*((1<<bits)-1))


def statistics(n,over,means,gain,e):
    """Lower simultaneous confidence bound for inf_c D(c)."""
    delta=(LEVEL/n).sqrt()+over*ONE/n+e
    if delta.hi>S:
        return dict(reject=False,reason="unresolved harmonics")
    gap=None
    for i in range(-MESH,MESH+1):
        c=ONE*i/MESH
        terms=(-3*ONE/4-2*c-c*c,ONE/2+c,-ONE/4)
        H=sum(I(a.mag())*v for a,v in zip(terms,gain,strict=True))
        det=ONE/2+c+c*c+sum(a*v*u for a,v,u in zip(terms,gain,means,strict=True))
        value=(det-H*delta).lo
        gap=value if gap is None else min(gap,value)
    lower_score=lower(I(gap)-3*ONE/(MESH*MESH))
    return dict(reject=lower_score.lo>0,**packed(lower=lower_score,delta=delta))


def classify(hist,bits=12,cap=64,k=".5",T=".16",target="3"):
    """Dictionary code -> count. Floor the b-bit code at fixed q^2 cap.

    Both tests must reject to claim both results at one-sided 5 percent.
    The amplitude and weight are arbitrary, the Gaussian variance is fixed
    from T and omega=1. Counts include all saturated events.
    """
    k,T,cap=interval(k),interval(T),interval(cap)
    demand(k.lo>0 and cap.lo>0 and (k*k*cap).hi<=100*S,"uncalibrated setting")
    gain=coefficients(k,T)
    n,m1,m2,over,means=quantized(hist,bits,cap,k)
    sign=detect(n,m1,m2,bits,target)
    fit=statistics(n,over,means,gain,bin_error(bits,cap,k))
    return dict(joint=sign["negative"] and fit["reject"],n=n,over=over,
                binder=sign,locations=fit)


def power_check(rows,d,bits,tail,rho,e):
    """Return a joint power certificate for one detector and alternative."""
    if not rows:
        return
    price=1/(4*d*COUNT*COUNT)
    cells=[]
    for i in range(COUNT):
        _,r,s,q=budget(i,bits)
        cells.append((price+2*q,s,s*s*(1-1/d)*r*r))

    def check(n):
        levels=[w-radius(v,s,n,LOG_SIGN) for w,v,s in rows]
        margin=I(min(
            min(levels[i].lo,levels[i+1].lo)
            -(cost+radius(v,s,n,LOG_NULL)).hi
            for i,(cost,s,v) in enumerate(cells)))
        freq=(2*LOG_FREQ/n).sqrt()
        sat=tail+(2*tail*LOG_TAIL/n).sqrt()+2*LOG_TAIL/(3*n)
        alpha=(LEVEL/n).sqrt()+sat+e
        gap=rho-freq-(LEVEL/n).sqrt()-2*(sat+e)-12*ONE/(MESH*MESH)
        return margin,lower(gap),upper(sat),upper(alpha)

    def proved(n):
        v,w,_,alpha=check(n)
        return min(v.lo,w.lo,S-alpha.hi)>RESERVE.hi

    if not proved(10**7):
        return
    a,b=1,10**7
    while a+1<b:
        m=(a+b)//2
        if proved(m):
            b=m
        else:
            a=m
    m,w,sat,alpha=check(b)
    return dict(shots=b,bits=bits,**packed(sign_margin=m,
            location_margin=w,tail=tail,saturated_fraction=sat,
            histogram_error=e,normalized_score=rho,delta=alpha))


def choices(env,meta,k,rho,target,bits_caps):
    tau=box(meta["tau"])
    d=pt(target)
    rows_by_cap={}
    plans=[]
    for bits,cap in bits_caps:
        if cap not in rows_by_cap:
            rows_by_cap[cap]=score(env,tau*tau,cap*ONE,d)
        at=(tau*(cap*ONE).sqrt()).lo*env.d//S
        tail=upper((I(sum(env.density[at:]))/env.d+env.err[0])/env.lo[0])
        err=upper(bin_error(bits,cap*ONE,k))
        val=power_check(rows_by_cap[cap],d,bits,tail,rho,err)
        if val:
            plans.append(dict(cap=cap,target=target,**val))
    return plans


def run():
    failures=6*exp(-LOG_FREQ)+exp(-LOG_TAIL)+(COUNT+1)*exp(-LOG_SIGN)
    demand(failures.hi<scaled(".05") and exp(LOG_NULL).lo>20*S
           and exp(LEVEL/2).lo>120*S,"joint power/level")
    path=DEST/"rounded.json"
    source=verified(path)
    ref=verified(BLIND)
    clip=verified(CLIPPED)
    items=[]
    for index in (1,2):
        n,t,d,slots,cap,_=JOBS["rounded"][index]
        point=(".04482",".16",".427")
        env,meta=measure(n,t,d,slots,cap,point)
        prior=source["rows"][index]
        demand(all(prior["cold"][a]==v for a,v in meta.items()),"quadrature metadata")
        datum=next(q for q in ref["rows"] if (q["kind"],q["N"])==("rounded",n))
        base=next(q for q in clip["rows"] if (q["kind"],q["N"])==("rounded",n))
        k=box(datum["frequency"])
        T=box(meta["T"])
        coefficients(k,T)
        demand(k.lo==k.hi and T.lo==T.hi==scaled(".16"),"exact frequency and T")
        rho=lower(box(datum["normalized"]))
        trials=[]
        for target in ("3","3.15"):
            settings=set((q["bits"],q["cap"]) for q in base["plans"]
                         if q["target"]==target)
            settings.update((bits,c) for bits in (12,16) for c in (48,52,64,68,72))
            trials+=choices(env,meta,k,rho,target,sorted(settings))
        plans=[]
        for bits in (12,16):
            for target in ("3","3.15"):
                opts=[p for p in trials if p["target"]==target and p["bits"]==bits]
                if opts:
                    plans.append(min(opts,key=lambda p:p["shots"]))
        demand(any(p["target"]=="3" and p["bits"]==12 for p in plans),"joint sign")
        items.append(dict(kind="rounded",N=n,plans=plans,**packed(frequency=k,T=T)))
        print(n,[(p["target"],p["bits"],p["cap"],p["shots"]) for p in plans],
              flush=True)
    return dict(**provenance((*SCRIPTS,"crossing_scaling_blind",
                 "crossing_scaling_clip","crossing_scaling_joint"),
                 (path,BLIND,CLIPPED)),passed=True,rows=items,
                **packed(type_II_upper=failures,reserve=RESERVE),
                cells=COUNT,half_grid=MESH,
                scope="One predeclared histogram and target, two simultaneous "
                "rejections on the same IID sample. One-sided size at most 5% for "
                "the union null and power at least 95% at the listed Gibbs law.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,default=OUT)
    dest=cli.parse_args().output
    if dest.exists():
        raise FileExistsError(dest)
    write(dest,run())
