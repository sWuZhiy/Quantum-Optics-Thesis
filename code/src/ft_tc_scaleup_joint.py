"""Uncut oscillator guarantee for calibrated Delta=.30, two temperatures."""
from pathlib import Path
import argparse
from ft_tc_scaleup_pressure import (CODE, I,S,ONE,ZERO,fmt,box,point,lo,hi,pm,power,
    TEMP,LENGTHS,coex,load,enclosure,budget,state,suggest)
from ft_tc_scaleup_profile import (validate, constants, C0, B0, SPLIT, LEFT, RIGHT, EXTRA,
                                     START, PI_ROOT, quantum, decay)
from ft_tc_global_report import write
from ft_tc_scale_field import provenance
from ft_tc_open_trace import demand


def compare(ref,z,N):
    """Use a common constant on each side, which cancels out of U and n."""
    demand(N>=START,"Gaussian core scale")
    st,sw=point(z["step_T"]),point(z["step_w"])
    tmax=TEMP+point(z["tau"])+st
    err=sum((point(row["log_ratio"]) for row in z["norm"]),ZERO)*tmax/N
    y=box(z["photons"])+pm(err/sw+ONE/N)
    u=box(z["heat"])+pm(err*(1+tmax/st))
    a=y/box(ref["P"])
    b=u/box(ref["Q"])
    return dict(N=N,Y=y.pair(),U=u.pair(),Y_frac=a.pair(),U_frac=b.pair(),
                passed=max((a-1).mag(),(b-1).mag())<=point(".05").lo)


def shot(ref,z,N,m):
    """Tail bounds for four separate settings, m copies per energy setting."""
    demand(N>=START and m>=1,"sample budgets")
    M,P,Q=map(box,(ref["M"],ref["P"],ref["Q"]))
    st,tau=point(z["step_T"]),point(z["tau"])
    ma=TEMP+tau+st
    temp=TEMP+pm(tau)
    # Each independent energy sample is a projection of TOTAL energy.
    a=box(z["heat"])
    margin=I(min((a-point(".95")*Q).lo,(point("1.05")*Q-a).lo))
    demand(margin.lo>0,"energy margin")
    beta_step=lo(st/(ma*ma))
    tail=ZERO
    for k in z["norm"]:
        exponent=lo(N*beta_step*margin/2-point(k["log_ratio"]))
        if exponent.lo<=0:return None
        tail+=2*decay(m*exponent)

    # One quadrature sample per temperature. The estimator is the difference
    # of the two squared raw readings. No photon-number measurement here.
    r=(14*ONE/(4*N*lo(temp))).sqrt()
    leak=hi(2*quantum(temp)*decay(14*ONE))
    cold=point(".004")*lo(P)
    lower=point(".958")*hi(P)
    upper=point("1.047")*lo(P)
    demand((lower-cold).lo>=(point(".95")*hi(P)).hi and
           upper.hi<=(point("1.05")*lo(P)).lo and (cold.sqrt()-r).lo>0,"thresholds")
    x0=lo(power(cold.sqrt()-r,2)/M)
    x1=hi(power(lower.sqrt()+r,2)/M)
    x2=lo(power(upper.sqrt()-r,2)/M)
    x=point(z["hot_trial"])
    if min((x-x1).lo,(x2-x).lo)<=0:return None
    dist=I(min((x-x1).lo,(x2-x).lo))
    probs=[]
    for j,gap in enumerate((C0*x0,B0*dist*dist)):
        p=z["panels"][j]
        dl=point(p["F"][1])-point(p["F"][0])
        k=point(z["norm"][j]["log_ratio"]).exp()
        exponent=lo(N*(gap-dl)/ma)
        ext=lo(N*(EXTRA/2-dl)/ma)
        if min(exponent.lo,ext.lo)<=0:return None
        # ∫_{|s|>=a} exp(-s²) ds <= sqrt(pi) exp(-a²).
        # The exterior tail factor is covered at START, with half the gap
        # retained for exponential decay in N.
        demand((N*EXTRA/2/ma).lo>S,"exterior monotonicity")
        probs.append(hi(k*(decay(exponent)+decay(ext))+leak))
    failure=hi(tail+sum(probs,ZERO))
    return dict(N=N,energy_repeats=m,preparations=2*m+2,energy_tail=fmt(tail.hi),
                margin=fmt(margin.lo),x=[fmt(v.lo) for v in (x0,x1,x2)],blur=fmt(r.hi),
                photon_tail=[fmt(h.hi) for h in probs],failure=fmt(failure.hi),
                passed=failure.hi<=S//20)


def find(test):
    l,r=99,100
    while True:
        out=test(r*10**5)
        if out and out["passed"]:break
        r*=2
        demand(r<10**9,"resource overflow")
    while l+1<r:
        m=(l+r)//2
        out=test(m*10**5)
        if out and out["passed"]:r=m
        else:l=m
    return test(r*10**5)


def case(folder,ref,tau,st):
    M=box(ref["M"])
    sw=point(".000007")
    z=enclosure(folder,ref,tau,st,sw,point("1e-11"))
    z["norm"]=constants(tau,st,sw,M)
    checks=[]
    for j,panel in zip((-1,1),z["panels"],strict=True):
        t=TEMP+j*tau
        for (dt,df),a in zip(((ZERO,ZERO),(-st,ZERO),(st,ZERO),(ZERO,-sw),(ZERO,sw)),
                             [panel["F"]]+panel["sides"],strict=True):
            c=state(folder,t+dt)
            checks.append(validate(c,M*(1+df),j,point(a[0]),point(a[1])))
    z["hot_trial"]=fmt(suggest(state(folder,TEMP+tau),M)[0].lo)
    z["proof_cells"]=checks
    z["simple"]=budget(ref,z)
    z["means"]=find(lambda N:compare(ref,z,N))
    z["shots"]=[find(lambda N:shot(ref,z,N,m)) for m in (1,4,16,100)]
    print(z["tau"],z["means"]["N"],[s["N"] for s in z["shots"]],flush=True)
    return z


def run(folder):
    paths=[p for n in LENGTHS for p in load(folder,n)[1]]
    paths.extend(folder/f for f in ("run.ps1","register.ps1","watch.ps1"))
    meta=provenance((*CODE,"scaleup_joint","scaleup_profile","deep_bound"),paths)
    ref=coex(folder,point("1e-11"),point(".00005"),point(".000003"))
    command=point(".5225161172")
    nominal=1/(16*command*command)
    demand(box(ref["M"]).lo<nominal.lo<=nominal.hi<box(ref["M"]).hi,"rounded setting")
    settings=((".00035",".00014"),(".0004",".000136"),(".0007",".000136"),(".001744405458",".000045"))
    cases=[case(folder,ref,point(tau),point(st)) for tau,st in settings]
    demand(meta["hashes"]==provenance((*CODE,"scaleup_joint","scaleup_profile","deep_bound"),
                                      paths)["hashes"],"inputs changed")
    return dict(**meta,passed=True,delta="0.3",reference=ref,nominal_g=fmt(command.lo),cases=cases,
                scope="Fixed g inside the certified bracket, noiseless canonical preparations, no cutoff.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
