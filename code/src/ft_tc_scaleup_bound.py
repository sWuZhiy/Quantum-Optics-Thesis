"""Certified double-mean finite-size thresholds for the complete quantum ring.

Inputs are the same two-temperature tests as ft_tc_strong_size_mean.  The
partition bounds use nonzero-frequency bridge control and separate masses
on the inward and outward chords. No stochastic estimate enters a decision.
"""
import argparse
from pathlib import Path

from ft_tc_enclosure import I, S, ONE, ZERO, fmt
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, pm, power, provenance
from ft_tc_scaleup_bound_modes import modes
from ft_tc_strong_chart import Strong
from ft_tc_strong_cold_variance import coefficients, barrier
from ft_tc_strong_size_mean import bounds, placement, SOURCES, TARGET
from ft_tc_strong_size_kernel import hi, lo, RING, qtail, PI_ROOT, decay
from ft_tc_upper_join import verified

CODE=tuple(dict.fromkeys((*SOURCES,"scaleup_bound_modes","scaleup_bound_active",
                         "strong_cold_variance","deep_trace","scaleup_bound")))
C=point(".09")
D=point(".7")


def log_cost(ratio):
    """Bound max(0,log(ratio)) by summing atanh powers."""
    if ratio.hi<=S:
        return ZERO
    x=(hi(ratio)-1)/(hi(ratio)+1)
    demand(0<x.hi<S,"log ratio")
    y=x*x
    total=ZERO
    for j in range(8):
        total+=x/(2*j+1)
        x*=y
    return hi(2*(total+x/(17*(1-y))))


def position(e,E,chi):
    """Stationary point of the displaced hot well in u=x/x*."""
    def r(a):
        return 1+a/(1+(1+3*a).sqrt())
    return I(r(e/chi).lo,r(E).hi)


def normalized_side(a,lost):
    """Upper side Gaussian correction via even inverse-series coefficients."""
    r=point(".24")
    length=(a.sqrt()*r)
    rem=45/(4*a*a*(1-27*r*r/4))
    return (1+lost/a+rem),hi(6*qtail(length)/PI_ROOT)


def masses(a,e,E,chi,U,cap,far,ratio):
    """Bounds on sqrt(a/pi)/C_N times integrals in v.

    C_N=1+3*T_min/(N*b*x^3) is common to all endpoints of a given
    comparison. Here a<=a_actual and ratio<=T_min/T_actual.
    """
    z=position(e,E,chi)
    demand(a.lo>=100*S and 0<e.lo<=E.hi<=S//5 and chi.lo>=S and
           z.hi<cap.lo<=U.lo and U.hi<=3*S and far.lo>0 and
           0<ratio.lo<=ratio.hi<=S and
           ((U-hi(z))*U.sqrt()).lo>=point(".24").hi,"mass domain")
    # Normal saddle. Integrate the linear term in 2*a*u^2, then bound the rest.
    lost=3*(1-ratio)/2
    k=1-2*C
    cold_main=(1+lost/a+105/(8*a*a*power(k,4)*k.sqrt()))/(1+e).sqrt()
    K=chi+E
    Y=(a*C).sqrt()
    y0=2*qtail(Y)/PI_ROOT
    y2=Y*decay(Y*Y)/PI_ROOT+y0/2
    y4=Y*Y*Y*decay(Y*Y)/PI_ROOT+3*y2/2
    cold_lo=(1-3*(1-chi/(K*K))/(2*a)-15*chi/(8*a*a*K*K*K)
             -y0-2*chi*y4/(a*K*K))/K.sqrt()
    height=I(min((C*(1-C)*(1-C)).lo,(D*(1-D)*(1-D)).lo))
    middle=2*(D*a).sqrt()*decay(a*height)/PI_ROOT
    # Complete part of the inactive ordered well on the cold side.
    alpha=point(".15")
    damp=e-e*e/(4*D*alpha)
    small=a*(1-alpha)
    main,pad=normalized_side(small,3*ONE/2)
    cold_hi=cold_main+middle+decay(a*damp)*(main+pad)/(1-alpha).sqrt()
    # At the hot endpoint the normal region is inactive.
    k=1-E-2*C
    hot_center=decay(a*e)*(1/(1-E).sqrt()+3/(2*a*k*k*k.sqrt()))
    Z=hi(z)
    W=chi*Z+E
    B=(3/(8*Z*Z)+3*chi/(4*Z*W)+15*chi*chi/(8*W*W))/W
    # Keep the central interval of the side change-of-variables.
    y=a.sqrt()*point(".24")
    r0=2*qtail(y)/PI_ROOT
    r2=y*decay(y*y)/PI_ROOT+r0/2
    hot_lo=(1-(3-B)/(2*a)-r0-3*r2/a)/(Z*W).sqrt()
    main,pad=normalized_side(a,lost)
    A=e/(Z*Z)
    hot_hi=hot_center+middle+main/(lo(z)*(lo(z)+A)).sqrt()+pad
    # The GT upper shifts the cutoff by at most eps in h.
    coeff=I(min(far.lo,((cap-hi(z))*(cap-hi(z))).lo))
    tail=hi(2*qtail((a*coeff*cap).sqrt())/(PI_ROOT*coeff.sqrt()))
    cold=I(cold_lo.lo,cold_hi.hi)
    hot=I(hot_lo.lo,hot_hi.hi)
    demand(min(cold.lo,hot.lo)>0,"retained wells")
    return dict(cold=cold,hot=hot,tail=tail,z=z)


def prefactor(m,dyn,base):
    """The K interval including bridges. Static GT terms pay r_N."""
    factor=box(dyn["factor"])
    bad,gt=point(dyn["bad"]),point(dyn["pref"])
    out={}
    for key in ("cold","hot"):
        local=m[key]
        miss=RING*(bad*(hi(local)+m["tail"])+gt*m["tail"])
        out[key]=base*(factor*local+I(0,miss.hi))
    return out


def prepare(v,dyn,settings,tau,inside,outside):
    """Quantities independent of the spin count after modes are bounded."""
    dt,err,dM=[point(settings[k]) for k in ("T_offset","T_device","M_offset")]
    x,M,t,b=v["x"],v["M"],v["t"],lo(v["c"])
    L,r=v["L"],v["r"]
    h=lo(tau-dt-dM/r)
    if h.lo<=0:
        return None
    si=lo(h*inside)
    so=lo(h*outside)
    etai=lo(si*r/(M+dM))
    etao=lo(so*r/(M+dM))
    step=I(max(si.hi,so.hi))
    span=tau+dt+step
    if span.hi>v["cap"].lo:
        return None
    band,om=t+pm(span),ONE+pm(I(max(etai.hi,etao.hi)))
    controls=(band,om,v["g"]+pm(point(settings["g_offset"])))
    for key,y in zip(("t","omega","g"),controls,strict=True):
        m=box(dyn[key])
        if not (m.lo<=y.lo<=y.hi<=m.hi):
            return None
    rate=lo(b*x*x*x/(2*band))
    denom=b*x*x
    chi=hi(hi(v["c"])/b)
    demand((box(dyn["cut"])/x).hi<=3*S,"cutoff ratio")
    cap=lo(power(box(dyn["cut"]).sqrt()-point(dyn["eps"]),2)/x)
    far=lo(2*(v["gap"]-dM-(tau+dt)*v["tail"]-
              step*I(max(v["tail"].hi,r.hi)))/denom)
    if far.lo<=0:
        return None
    def tilt(s):
        jump=I(min((s*r).lo,(etao*(M-dM)).lo))
        a=lo(2*((tau-dt)*r+jump-dM)/denom)
        u=hi(2*((tau+dt+I(max(0,s.hi)))*L+dM)/denom)
        return a,u
    tilts=[tilt(i) for i in (ZERO,-si,so)]
    e0,E0=tilts[0]
    ei,Ei=tilts[1]
    eo,Eo=tilts[2]
    if ei.lo<=0 or Eo.hi>S//5 or position(eo,Eo,chi).hi>=cap.lo:
        return None
    p,q=v["p"],v["q"]
    # Average ordered location on inward and outward secants.
    good=lo(1+(e0+ei)/(2*chi*(1+(1+3*E0).sqrt())))
    high=hi(1+(E0+Eo)/4)
    avg=I(good.lo,high.hi)
    ph=(M+pm(dM))*x*avg
    yt=x*I(S,position(eo,Eo,chi).hi)
    rt=v["s"].val(yt,0,1)
    excess=I(-(((tau+dt)*L+dM)*yt).hi,0)+(t+tau+pm(dt))*x*avg*rt
    heat=v["heat"]
    latent=excess+I(-(si*heat*band/band).hi,(so*heat*band/band).hi)+pm(2*err*heat)
    if min((ph-(1-TARGET)*p).lo,((1+TARGET)*p-ph).lo,
           (latent-(1-TARGET)*q).lo,((1+TARGET)*q-latent).lo)<=0:
        return None
    # T*C0/sqrt(omega) = sqrt(omega)/(1-exp(-omega/T)).
    base=om.sqrt()/(1-(-om/band).exp())
    return dict(v=v,dyn=dyn,tau=tau,si=si,so=so,etai=etai,etao=etao,
                tilts=tilts,rate=rate,chi=chi,cap=cap,far=far,
                ph=ph,latent=latent,band=band,avg=avg,base=base)


def trial(pre,n):
    v,dyn=pre["v"],pre["dyn"]
    p,q=v["p"],v["q"]
    a=n*pre["rate"]
    if n<dyn["N0"] or a.lo<100*S:
        return None
    masses_all=[]
    for e,E in pre["tilts"]:
        m=masses(a,e,E,pre["chi"],v["U"],pre["cap"],pre["far"],lo(lo(pre["band"])/hi(pre["band"])))
        f=prefactor(m,dyn,pre["base"])
        masses_all.append((m,f))
    (_,f0),(_,fi),(_,fo)=masses_all
    def cost(f,side):
        return log_cost(hi(f[side])/lo(f0[side]))
    ci,hi_=cost(fi,"cold"),cost(fi,"hot")
    co,ho=cost(fo,"cold"),cost(fo,"hot")
    t=hi(pre["band"])
    ppad=I(-(1+t*(ci+hi_)/pre["etai"]).hi,(1+t*ho/pre["etao"]).hi)/n
    qpad=I(-(t*t*(ci+hi_)/pre["si"]).hi,(t*t*(co+ho)/pre["so"]).hi)/n
    y=pre["ph"]+ppad
    u=pre["latent"]+qpad
    ep,eq=(y/p-1).mag(),(u/q-1).mag()
    def dump(m):
        return {k:v.pair() for k,v in m.items()}
    keys=("tau","si","so","etai","etao","cap","far","ph","latent","band","avg")
    return dict(N=n,passed=max(ep,eq)<TARGET.lo,a=fmt(a.lo),Y=y.pair(),Q=u.pair(),
                relative_P=fmt(ep),relative_Q=fmt(eq),chords=[fmt(z.hi) for z in (ci,hi_,co,ho)],
                ppad=ppad.pair(),qpad=qpad.pair(),
                mass=[dump(m) for m,f in masses_all],K=[dump(f) for m,f in masses_all],
                tilt=[[fmt(e.lo),fmt(E.hi)] for e,E in pre["tilts"]],
                **{k:pre[k].pair() for k in keys})

def reach(v,cut,tau,label,tiles=10):
    """Recheck the far comparison with a finer six-spin thermal cover."""
    radius=5*tau
    K=ONE
    panels=[]
    for i in range(-tiles,tiles):
        shift=I((i*radius/tiles).lo,((i+1)*radius/tiles).hi)
        span=v['t']+shift
        dual=coefficients(label,span)
        cert=barrier(dual,lo(v['M']),cut,span.inv())
        demand(cert is not None,"entire thermal tile")
        k,y,b=cert
        gap=lo(k+v["tail"]*I(max(0,shift.lo,-shift.hi)))
        K=I(min(K.lo,gap.lo))
        panels.append(dict(T=span.pair(),kappa=fmt(k.lo),value=fmt(y.lo),
                           slope=fmt(b.lo),effective=fmt(gap.lo)))
    demand(K.lo>v['gap'].hi,"far improvement")
    return dict(v,gap=K,cap=I(min(v['cap'].lo,radius.lo))),dict(
        radius=fmt(radius.lo),K=fmt(K.lo),panels=panels)

# Each pair is (inward chord length, outward chord length) as fractions
# of the guaranteed thermal distance. Only proof parameters are changed.
SCHEDULE=((".20",".25"),(".25",".32"),(".28",".38"),(".30",".42"),
          (".33",".46"),(".35",".5"),(".38",".52"))
FACTORS=("1","1.5","2","2.25","2.5","2.75","3")


def test_plan(v,dyn,setting,tau,inside,outside,grid,ceiling):
    pre=prepare(v,dyn,setting,tau,point(inside),point(outside))
    if pre is None:
        return None
    def check(k):
        u=trial(pre,k*grid)
        return u is not None and u["passed"]
    low,high=(dyn["N0"]-1)//grid,ceiling//grid
    if not check(high):
        return None
    while low+1<high:
        k=(low+high)//2
        if check(k):
            high=k
        else:
            low=k
    # Any selected size is rechecked, including its guaranteed full tail.
    rec=trial(pre,high*grid)
    demand(rec["passed"],"joint error criterion")
    return dict(**rec,inside=inside,outside=outside)


def design(v,dyn,setting,prev,factor):
    base=prev["best"]["N"]
    tau=point(prev["best"]["tau"])*point(factor)
    grid=10**(len(str(base))-6)
    ceiling=base
    winner=None
    ns=[]
    for inside,outside in SCHEDULE:
        item=test_plan(v,dyn,setting,tau,inside,outside,grid,ceiling)
        ns.append(None if not item else item["N"])
        if item and (not winner or item["N"]<winner["N"]):
            winner=item
    demand(winner is not None and winner["N"]<base,"improvement over original scale")
    return dict(factor=factor,tau=fmt(tau.lo),grid=grid,grid_N=ns,best=winner,
                original_N=base,ratio=(base*ONE/winner["N"]).pair())


def run(folder):
    files=[folder/k for k in ("peaks9.json","moments9.json","join9.json","size_mean.json")]
    peaks,moments,join,means=map(verified,files)
    demand(peaks["passed"] and join["passed"] and means["passed"] and
           peaks["order"]==join["order"]==moments["order"]==9 and
           means["target"]=="0.05","prior controls")
    cases=[]
    for row,prev in zip(peaks["cases"],means["cases"],strict=True):
        label=row["delta"]
        demand(label==prev["delta"],"field match")
        chart=Strong(moments,label)
        stations={}
        for tag in ("joint","P","Q"):
            z=row["stations"][tag]
            old=prev["stations"][tag]
            v=bounds(chart,z)
            cut=box(z["bounds"]["cut"])
            extra=label=="0.3985" and tag=="joint"
            if extra:
                tau=point(old["exact"]["best"]["tau"])
                v,cover=reach(v,cut,tau,label)
            else:
                cover=None
            dyn=modes(chart.d,v["t"]+pm(point(".000004")),v["g"]+pm(point("1e-10")),
                      ONE+pm(point("1e-7")),cut,old["exact"]["best"]["N"]//64,
                      panels=96,mats=48)
            record=dict(mode=dyn,far=cover)
            for key in ("exact","drift"):
                setting=placement(v,key=="drift")
                demand(all(val==old[key][k] for k,val in setting.items()),"placement")
                factors=FACTORS if extra else ("1",)
                data=[design(v,dyn,setting,old[key],u) for u in factors]
                record[key]=dict(setting=setting,designs=data)
                print(label,tag,key,[x["best"]["N"] for x in data],flush=True)
            stations[tag]=record
        cases.append(dict(delta=label,stations=stations))
    return dict(**provenance(CODE,files),passed=True,cases=cases,schedule=SCHEDULE,
                target=fmt(TARGET.lo),scope="Uniform sufficient spin count per exact thermal mean. "
                "All integers above each specified size. Not a lower bound or shot budget.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
