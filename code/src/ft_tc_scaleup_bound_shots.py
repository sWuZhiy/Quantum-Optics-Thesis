"""Fixed-temperature readout at the previous per-field preparation budgets."""
import argparse
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
from math import comb, isfinite
from statistics import median

from ft_tc_deep_center import Design, GAIN as CENTER_GAIN, requests
from ft_tc_enclosure import I, S, ZERO, ONE, fmt
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, power, pm, provenance
from ft_tc_scaleup_bound import CODE
from ft_tc_scaleup_bound_modes import modes
from ft_tc_strong_chart import Strong
from ft_tc_strong_cold_variance import coefficients, barrier
from ft_tc_strong_size import (round_up, sampling, passed, GAIN, CENTER_LIMIT,
                               MODULES)
from ft_tc_strong_size_kernel import (hi, lo, tilt, parameters, qtail, RING,
                                      certify_tail, normal_tail, ordered_tail,
                                      good_mass)
from ft_tc_upper_join import verified

SOURCES=tuple(dict.fromkeys((*CODE,*MODULES,"scaleup_bound_shots")))

TEMP=point(".125")
TOL=point(".05")


def anchor(chart,tau):
    label=chart.label
    a=chart.arc(TEMP)
    cap=point(".0075" if label=="0.3985" else ".0045")
    band=TEMP+pm(tau)
    c=chart.at(band)
    region=I(0,cap.hi)
    curv=-c.val(region,2)
    rate=I((region*c.val(region,1,1)+c.val(region,0,1)).mag())
    rate=I(max(c.val(region,0,1).mag(),rate.hi))
    gap,y,s=barrier(coefficients(label,band),lo(a["M"]),cap,band.inv())
    demand(curv.lo>0 and gap.lo>0 and y.lo>0 and s.lo>0 and a["x"].hi<cap.lo,
           "static support")
    vals=dict(t=TEMP,g=a["g"],p=a["P"],x=a["x"],cut=cap,c=curv,rt=rate,
              gap=gap,tail_t=ZERO,cap=tau)
    return {k:v.pair() for k,v in vals.items()},dict(value=fmt(y.lo),slope=fmt(s.lo))


def side(v,dyn,n,inner,outer,kind):
    below=kind=="normal"
    right=kind=="right"
    a=n*v["rate"]
    e0=TOL/20
    span=I(inner.lo,outer.hi)
    act=v["g"]-span if below else v["g"]+span
    crit={ "normal":e0, "left":1-TOL+e0, "right":1+TOL }[kind]
    gain=1-GAIN if kind=="left" else 1+GAIN
    half=crit.sqrt()*act/(gain*v["g"])
    if n<dyn["N0"] or act.lo<box(dyn["g"]).lo or act.hi>box(dyn["g"]).hi:
        return None
    shift=hi(point(dyn["eps"])/v["x"].sqrt())
    if half.lo<=shift.hi:
        return None
    edge=(hi(half)+shift if kind=="left" else lo(half)-shift)
    edge=hi(edge*edge) if kind=="left" else lo(edge*edge)
    u=lo(power(box(dyn["cut"]).sqrt()-point(dyn["eps"]),2)/v["x"])
    low=tilt(v,inner,below)
    high=tilt(v,outer,below)
    if not low or not high:
        return None
    e,E=low[0],high[1]
    z=I(low[3].lo,high[3].hi)
    if e.lo<=0 or z.hi>=u.lo or edge.hi>=u.lo:
        return None
    f=I(min(low[2].lo,high[2].lo,((u-I(max(z.hi,S)))*(u-I(max(z.hi,S)))).lo))
    if f.lo<=0:
        return None
    if below:
        bad=normal_tail(a,edge,e,f,u)
    else:
        if (right and edge.lo<=z.hi) or (not right and edge.hi>=z.lo):
            return None
        bad=ordered_tail(a,edge,e,E,f,z,u,right)
    good=good_mass(a,edge,v["chi"],E,z,u,right)
    if good.lo<=0:
        return None
    dynf=box(dyn["factor"])
    leak=point(dyn["bad"])*RING
    far=qtail((a*f*u).sqrt())/f.sqrt()
    weight=point(dyn["pref"])*RING
    odds=hi(((hi(dynf)+leak)*bad+(weight+leak)*far+leak*good)/(lo(dynf)*good))
    prob=hi(odds/(1+odds))
    return dict(miss=fmt(prob.hi),bad=fmt(bad.hi),good=fmt(good.lo),far=fmt(far.hi),
                a=fmt(a.lo),u=fmt(u.lo),e=fmt(e.lo),E=fmt(E.hi),z=z.pair(),
                control=act.pair(),blur=fmt(shift.hi),edge=fmt(edge.lo))


def estimate(design,n,measure):
    """Independent fresh read every time, including repeated localization."""
    plan=Design(**design["plan"])
    demand(type(n) is int and n>=plan.N,"certified system size")
    t=Fraction(design["temperature"])
    def draws(kind,g,count):
        y=[measure(kind,t,g) for _ in range(count)]
        if not all(map(isfinite,y)):
            raise ValueError("missing equilibrium sample")
        return y
    def query(g):
        return median(abs(y) for y in draws("center",g,design["repeats"]))
    def probe(g,key):
        return median(y*y for y in draws("side",g,design[key]))
    left,right=requests(query,plan,design["offset"])
    p=probe(right,"high_count")-probe(left,"low_count")
    if not isfinite(p) or p<=0:
        raise ArithmeticError("jump unresolved")
    return dict(P=p,g=(left+right)/2,g_pair=(left,right))


@lru_cache(None)
def ceiling_p(n,center):
    """Probability per draw whose majority tail fits the original budget."""
    def loss(p,count=n):
        return sum(comb(count,k)*p**k*(1-p)**(count-k)
                   for k in range(count//2+1,count+1))
    target=Fraction(CENTER_LIMIT.lo,S) if center else loss(Fraction(24,100),101)
    l,r=0,10**11//2
    while l+1<r:
        m=(l+r)//2
        if loss(Fraction(m,10**11))<=target:
            l=m
        else:
            r=m
    demand(n>0 and n%2 and loss(Fraction(l,10**11))<=target,"binomial budget")
    return I(l*(S//10**11))


def split(steps,repeats):
    n=101-(repeats-1)*steps//2
    low=n-int(n%2==0)
    high=n+int(n%2==0)
    demand(steps*repeats+low+high==202+steps and low>0,"shot split")
    return low,high


def certify(v,dyn,old,n,pad,offset,repeats=1):
    br=box([old.left,old.right])
    dg=point(old.g_error)
    gr=br+pm(dg)
    q=point(old.threshold)
    residual=(hi(br)-lo(br))/2**(old.steps+1)
    if not (dg.hi<pad.lo and 2*pad.hi<br.hi-br.lo):
        return None
    center={}
    for kind,gain in (("normal",1+CENTER_GAIN),("left",1-CENTER_GAIN)):
        threshold=q*gr/(v["g"]*v["p"].sqrt()*gain)
        t=tilt(v,pad-dg,kind=="normal")
        if not t:
            return None
        center[kind]=certify_tail(v,n,pad-dg,threshold,gr,kind,True)
    if not passed(center,ceiling_p(repeats,True)):
        return None
    radius=pad+residual
    inner=lo(offset-radius-dg)
    outer=hi(offset+radius+dg)
    if inner.lo<=0:
        return None
    events={k:side(v,dyn,n,inner,outer,k) for k in ("normal","left","right")}
    low,high=split(old.steps,repeats)
    if not (passed(dict(normal=events["normal"]),ceiling_p(low,False)) and
            passed(dict(left=events["left"],right=events["right"]),ceiling_p(high,False))):
        return None
    plan=old._replace(N=n,pad=fmt(pad.lo))
    settings=dict(plan=plan._asdict(),temperature=fmt(TEMP.lo),offset=fmt(offset.lo),
                  side_gain=fmt(GAIN.hi),repeats=repeats,low_count=low,high_count=high)
    return dict(N=n,center=center,tails=events,design=settings,radius=fmt(radius.hi))


def optimize(v,dyn,ref,repeats=1):
    old=Design(**ref["design"]["plan"])
    br=box([old.left,old.right])
    dg=point(old.g_error)
    gr=br+pm(dg)
    demand(v["g"].lo>br.lo and v["g"].hi<br.hi and old.steps in (21,23) and old.N==ref["N"]
           and point(old.T_error).lo==v['drift'].lo and point(ref["design"]["temperature"]).lo==TEMP.lo
           and point(ref["design"]["side_gain"]).lo==GAIN.lo,"same shot protocol")
    residual=(hi(br)-lo(br))/2**(old.steps+1)
    def check(n,k,j):
        if k==0:
            return certify(v,dyn,old,n,point(old.pad),point(ref["design"]["offset"]))
        def allowance(units):
            return 8*power(hi(gr),3)*(v["thermal"]+units*v["t"]/(n*v["x"]))
        pad=round_up(dg+allowance(k))
        offset=round_up(pad+residual+dg+allowance(j))
        return certify(v,dyn,old,n,pad,offset,repeats)
    grid=10**(len(str(old.N))-5)
    rows=[]
    if repeats==1:
        units=((0,0),(27,7),(26,5),(25,5),(26,4),(25,4),(26,3),(25,3))
    else:
        units=[(k,j) for k in ((15,16,17) if repeats==3 else (12,13,14)) for j in (3,4,5)]
    for k,j in units:
        l,h=(dyn["N0"]-1)//grid,(old.N+grid-1)//grid
        if not check(h*grid,k,j):
            rows.append(dict(k=k,j=j,N=None))
            continue
        while l+1<h:
            m=(l+h)//2
            if check(m*grid,k,j):
                h=m
            else:
                l=m
        res=check(h*grid,k,j)
        demand(res is not None,"verify chosen design")
        rows.append(dict(k=k,j=j,**res))
    keep=[z for z in rows if z["N"]]
    demand(keep and (repeats>1 or rows[0]["N"]),"valid designs")
    return dict(previous=old.N,grid=grid,options=rows,
                best=min(keep,key=lambda z:z["N"]),prior_settings=(rows[0]["N"] if repeats==1 else None),
                control=fmt(ceiling_p(repeats,True).lo),
                limits=[fmt(ceiling_p(k,False).lo) for k in split(old.steps,repeats)])


def run(folder):
    files=[folder/k for k in ("moments9.json","size.json")]
    moments,prior=map(verified,files)
    demand(moments["passed"] and moments["order"]==9 and prior["passed"],"inputs")
    cases=[]
    for label in ("0.3985","0.3995"):
        ref,=[u for u in prior["cases"] if u["tag"]=="fixed_T" and u["delta"]==label]
        old=ref["targets"][".05"]["retuned"]
        chart=Strong(moments,label)
        tau=point(old["design"]["plan"]["T_error"])
        raw,proof=anchor(chart,tau)
        v=parameters(raw,TEMP,tau)
        dyn=modes(chart.d,v["t"],v["g"]+pm(point("1e-7")),ONE,box(raw["cut"]),
                  old["N"]//5,panels=48,mats=32)
        data=optimize(v,dyn,old)
        print(label,old["N"],[w["N"] for w in data["options"]],flush=True)
        alternatives=[optimize(v,dyn,old,repeats) for repeats in (3,5)]
        print(label,"repeated",[w["best"]["N"] for w in alternatives],flush=True)
        cases.append(dict(delta=label,mode=dyn,anchor=raw,barrier=proof,**data,
                          repeated=alternatives))
    return dict(**provenance(SOURCES,files),passed=True,cases=cases,target=fmt(TOL.lo),
                combined=sampling([w["best"] for w in cases]),
                single=sampling([cases[0]["best"]]),
                scope="Same exact fixed temperature, gain and control tolerances as retuned. "
                      "Fresh independent Gibbs preparations for every call to estimate.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
