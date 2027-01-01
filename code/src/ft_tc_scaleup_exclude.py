"""Finite quantum photon contrast exclusion for the original two-temperature window.

Every integer N in each panel is checked at once. The dynamic bounds
are for a restricted imaginary-time bridge, NOT a static approximation.
"""
import argparse
from pathlib import Path

from ft_tc_enclosure import I, S, fmt, ZERO, ONE
from ft_tc_scale_field import point, box, power, provenance
from ft_tc_strong_size_kernel import hi, lo, RING, decay, quantum
from ft_tc_strong_cold_variance import margin
from ft_tc_strong_chart import Strong
from ft_tc_scaleup_bound_modes import modes
from ft_tc_open_trace import demand
from ft_tc_upper_join import verified
from ft_tc_global_report import write

CODE=("scaleup_exclude","scaleup_bound_modes","scaleup_bound_active","strong_cold_variance","strong_size_kernel",
      "strong_chart","scale_field","upper_join","enclosure","global_report","open_trace")
LABEL="0.3985"
V=point("1.22")


def squared(x):
    return I(0 if x.lo<=0<=x.hi else (x*x).lo,(x*x).hi)


def thermal_weights(x):
    if x.hi < -32*S:
        return I(0,decay(-x).hi)
    return I(0 if x.lo < -32*S else lo(x).exp().lo,hi(x).exp().hi)


def tail_bound(mode,nlo,nhi,t,tau,x,curv,speed,gap):
    """Upper bound on missing mass with weight 1+v^2 on the half line.

    Applies also after the hot-side anchor renormalization (factor <= 1).
    """
    r=lo(V-point(mode["eps"])/x.sqrt())
    d=hi(V-r)
    demand(r.lo>S and d.lo>0,"inner cutoff")
    kappa=lo(curv*squared(x*(r*r-1))/2-speed*tau)
    demand(0<kappa.lo<=gap.lo,"exterior field penalty")
    q=lo(nlo*x*kappa/t)
    # For y >= r, bound exp(-q y^2) by its tangent in log.
    a=1/(2*q*r)
    integral=hi(decay(q*r*r)*a*(1+(r+d)*(r+d)+2*(r+d)*a+2*a*a))
    # Bad bridges. Brownian centroid sup has squared tail <= 2 exp(-t s/2).
    # Use 1+vbar^2 <= 1+2v^2+2d^2 sup^2/Zmax^2.
    b=hi(d*d*(1+2/(t*mode["Zmax"]**2)))
    demand(b.hi<S//2,"Brownian tail")
    local=hi(r*(nhi*x*r*r*speed*tau/t).exp())
    bad=point(mode["bad"])*((1+2*r*r+2*b)*local+2*integral)
    return hi(RING*(point(mode["pref"])*integral+bad))


def score_extreme(cells,tail,upper):
    """Adversarial mean with box weights and tail score cost.

    Sort is implicit in the order of v bins. The extremal measure switches
    between the two density bounds just once. Integer numerators are in
    units of 1/S^2 and denominators in 1/S.
    """
    den=num=0
    deltas=[]
    for y,z in cells:
        score=y.hi if upper else y.lo
        start,stop=(z.hi,z.lo) if upper else (z.lo,z.hi)
        den+=start
        num+=start*score
        deltas.append((score,stop-start))
    num+=tail.hi*S*(1 if upper else -1)
    demand(den>0,"normalization")
    def quotient():
        return -(-num//den) if upper else num//den
    best=quotient()
    for score,dw in deltas:
        den+=dw
        num+=score*dw
        demand(den>0,"retained weight")
        best=(max if upper else min)(best,quotient())
    demand(0<best<(2*S if upper else S),"score range")
    return I(best)


def build(folder):
    paths=[folder/v for v in ("moments10.json","peaks10.json","cold_variance.json",
                              "size_mean.json","join10.json")]
    data,p,cv,y,j=map(verified,paths)
    demand(all(r["passed"] for r in (data,p,cv,y,j)),"reference")
    c=Strong(data,LABEL)
    def station(doc):
        return next(z for z in doc["cases"] if z["delta"]==LABEL)["stations"]["joint"]
    first=station(cv)
    st=station(p)
    n0=first["min_N"]
    t,g,x,P,Q=[box(st[key]) for key in ("T","g","x","P","Q")]
    tau=point(first["tau"])
    temp=I((t-tau).lo,(t+tau).hi)
    demand(first["tau"]==station(y)["exact"]["best"]["tau"] and
           box(first["T"]).lo<=temp.lo<=temp.hi<=box(first["T"]).hi and
           quantum(temp).lo>0 and (V*V*x).hi<c.cut.lo,"inside reference")
    # Reuse the six-site beta coefficients on the old, wider interval.
    gap=point("4e-7")
    X=point(".012")
    poly=[point(v) for v in first["coefficients"]]
    val,slope=margin(poly,1/(16*g*g)-gap,X,1/temp)
    demand(min(slope.lo,val.lo)>0 and (1/(16*g*g)-gap).lo>0,"far field")
    big=I(0,X.hi)
    small=I(0,c.cut.hi)
    a=c.at(temp)
    curv=-a.val(big,2)
    speed=I(a.val(big,0,1).mag())
    b=-a.val(small,2)
    rt=a.val(small,0,1)
    demand(min(b.lo,curv.lo,rt.lo)>0,"local signs")
    return dict(paths=paths,t=t,g=g,x=x,P=P,Q=Q,tau=tau,n0=n0,temp=temp,
                c=c,curv=curv,speed=speed,b=b,rt=rt,gap=gap)


def band(ref,mode,lo_n,hi_n,res):
    demand(mode["N0"]<=lo_n<=hi_n,"panel order")
    N=I(lo_n*S,hi_n*S)
    x,t,tau,P,Q=(ref[k] for k in ("x","t","tau","P","Q"))
    b,rt=ref["b"],ref["rt"]
    outer=tail_bound(mode,lo_n,hi_n,ref["temp"],tau,x,ref["curv"],ref["speed"],ref["gap"])
    segs=mode["rows"]
    n=len(segs)
    bins=[]
    step=V/res
    for j in range(res):
        v=I((step*j).lo,(step*(j+1)).hi)
        u=v*v
        k=u*x*n/ref["c"].cut
        factors=[box(segs[i]["factor"]) for i in range(k.lo//S,min(n,k.hi//S+1))]
        f=I(min(h.lo for h in factors),max(h.hi for h in factors))
        d0=u*x*squared(x*(u-1))*b/2
        bins.append((u,f*step,d0))
    out=[]
    for sign in (-1,1):
        a=N/(t+sign*tau)
        # Divide the hot measure by the leading ordered-well Boltzmann factor.
        tilt=tau*rt*x
        pivot=tilt if sign==1 else ZERO
        cells=[(u,z*thermal_weights(a*(sign*tilt*u-pivot-d0))) for u,z,d0 in bins]
        out.append(score_extreme(cells,outer,sign==1))
    # |Y_B - E[centroid^2]| <= 1/N on this temperature range.
    demand(ref["temp"].lo>point(".12").hi and ref["temp"].hi<S//6,"photon correction")
    bound=hi(out[1]-out[0]+2/(lo_n*P))
    return dict(first=lo_n,last=hi_n,res=res,tail=fmt(outer.hi),cold_min=fmt(out[0].lo),
                hot_max=fmt(out[1].hi),contrast_max=fmt(bound.hi))


SCHEDULE=[(8000,240),(12000,240),(22000,360),(30000,360),(34000,610),(38000,900),
          (40000,1220),(41000,1220),(41500,2200),(42000,2440),(42300,3660),
          (42500,4880),(42600,6100),(42700,7320),(42800,9760)]


def run(folder):
    ref=build(folder)
    n=ref["n0"]
    mode=modes(point(LABEL),ref["temp"],ref["g"],ONE,ref["c"].cut,n,panels=96)
    panels=[]
    for top,r in SCHEDULE:
        stop=top*10**6
        panel=band(ref,mode,n,stop,r)
        demand(point(panel["contrast_max"]).hi<point(".95").lo,"inconclusive contrast")
        panels.append(panel)
        print(stop,panel["contrast_max"][:14],flush=True)
        n=stop+1
    return dict(**provenance(CODE,ref["paths"]),delta=LABEL,tag="joint",passed=True,
                environment={k:v.pair() for k,v in ref.items() if isinstance(v,I)},
                old=ref["n0"],min_N=n,panels=panels,mode=mode,
                scope="Necessary size for both corrected means at the specified half-window.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
