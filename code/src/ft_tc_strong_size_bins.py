"""Centroid lower bounds for finite quantum peak and valley window counts."""
import argparse
from math import comb
from pathlib import Path

from ft_tc_deep_bins import costs, integral, W, VALLEY
from ft_tc_deep_bins_slice import calibration, INNER, OUTER, BUFFER, SCALE
from ft_tc_enclosure import I, ONE, ZERO, S, fmt
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, power, pm, provenance
from ft_tc_strong_size import MODULES
from ft_tc_strong_size_kernel import lo, hi, qtail, quantum, decay, PI_ROOT
from ft_tc_upper_join import verified

SOURCES = (*MODULES,"deep_bins","deep_bins_slice","strong_size_bins")
PANEL = 96
AMIN = 14
BETA = point(".75")
RULES = {2:(256,150,324),8:(38,28,68)}
BUDGET = {"0.3995": ("1e-9","2.5e-7"), "0.3985": ("1e-9","1e-6")}


def envelope(bounds,dg,dt):
    """Drift is measured from the true coexistence point, including rounding."""
    t,g,x,p,cut,c,L,cap,gap,tail = [box(bounds[k]) for k in
        ("t","g","x","p","cut","c","rt","cap","gap","tail_t")]
    demand(min(c.lo,x.lo,p.lo,g.lo,gap.lo)>0 and dt.hi<=cap.lo and
           min(dt.lo,dg.lo,L.lo,tail.lo)>=0 and not (p-x/(16*g*g)).sign(),
           "anchor coverage")
    xi = ONE+pm(dg)/g
    calibration(xi)
    T = t+pm(dt)
    b = lo(c)
    norm = b*x*x
    band = norm*x/(2*T)
    dM = dg*(2*g+dg)/(16*g*g*power(g-dg,2))
    E = hi(2*(dM+L*dt)/norm)
    far = lo(2*(gap-dM-tail*dt)/norm)
    U = lo(cut/x)
    inside = I(min(INNER.lo,U.sqrt().lo-S))
    demand(inside.lo>0 and E.hi<point(".1").lo and far.lo>0, "window margin")
    return dict(G=quantum(T),A=band,chi=hi(hi(c)/b),E=E,far=far,U=U,inner=inside,
                gamma=lo(4*T*p*BUFFER*BUFFER),D=hi(E+2*E*E))


def whole(E,f,U,a):
    """sqrt(A) integral of the full weight about either reference.

    An overall exp(A (E+2E^2)) has been stripped off.  The remaining
    majorants are uniform for A>=a; neither contains a high curvature.
    """
    demand(a.lo>=AMIN*S and E.hi<S//10, "normalization")
    center = side = ZERO
    c,o = (a/2).sqrt(),a.sqrt()/2
    for j in range(PANEL):
        t = I(j*S,(j+1)*S)/PANEL
        u = t*t/2
        center += decay((c*t)*(c*t)*((ONE-u)*(ONE-u)-E))
        z = ONE-t/2
        side += decay((o*t)*(o*t)*BETA*z)/(2*z.sqrt())
    center *= c/PANEL
    side *= o/PANEL
    k = (ONE/4-E).sqrt()
    center += qtail(c*k)/k
    side += qtail(o*(BETA/2).sqrt())/(2*(BETA/4).sqrt())+PI_ROOT/(4*BETA.sqrt())
    tail = qtail((a*f*U).sqrt())/f.sqrt()
    return hi(2*(center+side+tail))


def rates(env,ref,peak):
    """Use the same reference cost for the numerator and its valley."""
    r = env["A"]
    if ref.lo==0:
        # Same envelope as the old central comparison, now with E normalized.
        return costs(ZERO if peak else VALLEY,env["inner"] if peak else OUTER,
                     dict(lo=lo(r),hi=hi(r)*env["chi"],drift=hi(r)*env["E"]),peak,PANEL)
    w = env["inner"] if peak else OUTER
    center = ref if peak else VALLEY
    result = []
    for j in range(PANEL):
        y = center+w*I((2*j-PANEL)*S,(2*j+2-PANEL)*S)/PANEL
        u = y*y
        z = u*(u-ONE)*(u-ONE)
        drift = env["E"]*I((u-ONE).mag())
        result.append(hi(r*(env["chi"]*z+drift)) if peak else lo(r*(z-drift)))
    return result


def window_bound(bounds,dg,dt,step):
    env = envelope(bounds,dg,dt)
    a,r = lo(env["A"]),hi(env["A"])
    L = env["inner"]
    ps = [rates(env,i,True) for i in (ZERO,ONE)]
    vs = [rates(env,i,False) for i in (ZERO,ONE)]
    pmax = I(max(z.hi for tab in ps for z in tab))
    vmin = I(min(z.lo for tab in vs for z in tab))
    loss = hi(r*env["D"])
    demand((env["gamma"]-loss).lo>vmin.hi>pmax.hi>0,"all-size attenuation")
    K = whole(env["E"],env["far"],env["U"],AMIN*ONE)
    leak = 2*decay(32*ONE)

    def witness(n):
        demand(n>=10**6 and n*a.lo>=AMIN*S and n*env["gamma"].lo>=32*S,
               "path margin")
        stat = K*(n*loss).exp()/(n*a).sqrt()
        ratios = []
        for p,v in zip(ps,vs,strict=True):
            ins = integral(p,L,n)
            out = integral(v,OUTER,n)
            ratios.append(((ONE-leak)*ins/(env["G"]*(out+leak*stat))).lo)
        return dict(N=n,ratio_lower=fmt(min(ratios)),center=fmt(ratios[0]),
                    ordered=fmt(ratios[1]),full_weight=fmt(stat.hi))

    lower = max(-(-AMIN*S//(step*a.lo)), -(-32*S//(step*env["gamma"].lo)),
                -(-10**6//step))
    upper = 80*S//(step*a.lo)
    demand(lower<upper and point(witness(upper*step)["ratio_lower"]).lo>=max(RULES)*S,
           "contrast bracket")
    options = {}
    for target in RULES:
        l,h = lower-1,upper
        while l+1<h:
            j = (l+h)//2
            if point(witness(j*step)["ratio_lower"]).lo>=target*S:
                h = j
            else:
                l = j
        options[str(target)] = witness(h*step)
        lower = h
    return dict(g_error=fmt(dg.hi),T_error=fmt(dt.hi),grid=step,
                envelope={k:v.pair() for k,v in env.items()},
                K=fmt(K.hi),pmax=fmt(pmax.hi),vmin=fmt(vmin.lo),options=options)


def floor(record,ratio,last):
    """A positive probability for every peak, not a count relative to a valley."""
    env = {k:box(v) for k,v in record["envelope"].items()}
    n = record["options"][str(ratio)]["N"]
    L,E = env["inner"],env["E"]
    demand(last>=n,"counter range")
    a,b = n*lo(env["A"]),last*hi(env["A"])
    # s=sqrt(A)*(v-c), |s|<=w sqrt(a) for all allowed sizes.
    half = L*a.sqrt()
    k = (env["chi"]+E).sqrt()
    center = (PI_ROOT-2*qtail(half*k))/k
    h = env["chi"].sqrt()*(ONE+L)*(2+L)
    # Lower bounds need genuine exponentials, never the capped tail upper.
    cost = E*(2+L)*b.sqrt()*half
    demand(cost.hi<32*S and (env["D"]*b).hi<32*S,"uncapped lower bound")
    ordered = (PI_ROOT-2*qtail(half*h))/h*(-cost).exp()
    mass = I(min(center.lo,ordered.lo))
    prob = (ONE-2*decay(32*ONE))*mass*(-b*env["D"]).exp()/(env["G"]*point(record["K"]))
    demand(prob.lo>0,"peak probability")
    return dict(begin=n,end=last if E.hi else None,minimum=fmt(prob.lo))


def budget(ratio,minimum):
    """Exact binomial errors for eight claims plus a Chernoff shortage bound."""
    m,k,mu = RULES[ratio]
    cap = -(-mu*S//minimum.lo)
    fp = 8*sum(comb(m,j) for j in range(k,m+1))*ONE/2**m
    fn = 8*sum(comb(m,j)*ratio**j for j in range(k))*ONE/(1+ratio)**m
    short = 8*decay((mu-m)**2*ONE/(2*mu))
    demand(max(fp.hi,(fn+short).hi)<point(".03").lo and cap*minimum.lo>=mu*S,
           "counter error")
    return dict(cap_per_station=cap,hit_count=m,threshold=k,false=fmt(fp.hi),
                miss=fmt((fn+short).hi),minimum=fmt(minimum.lo))


def detector(bounds,dg,dt):
    """Reserve explicit slack around the nominal controls and detector scale."""
    result = {}
    for k,y,tol in (("g",box(bounds["g"]),dg),("T",box(bounds["t"]),dt),
                    ("phi",box(bounds["p"]).sqrt(),box(bounds["p"]).sqrt()*SCALE)):
        unit = S//10**12
        mid = I(((y.lo+y.hi+unit)//(2*unit))*unit)
        left = tol-I((mid-y).mag())
        demand(left.lo>0,"control interval "+k)
        result[k] = dict(value=fmt(mid.lo),spare=fmt(left.lo))
    return result


def group(rows):
    """Use one common size at the two temperatures of a peak pair."""
    output = []
    for row in rows:
        label = row["delta"]
        v = row["bounds"]
        dg,dt = map(point,BUDGET.get(label,("2e-11","1e-8")))
        # The warm 0.3995 Q station has less margin at distant fields.
        if label=="0.3995" and row["tag"]!="fixed_T":
            dg,dt = point("5e-10"),point("1e-7")
        rate = (box(v["c"])*power(box(v["x"]),3)/(2*box(v["t"]))).lo
        step = 10**max(0,len(str(S//rate))-2)
        opts = {name:window_bound(v,g,t,step) for name,g,t in
                (("exact",ZERO,ZERO),("band",dg,dt))}
        output.append(dict(delta=label,station=row["tag"],detector=detector(v,dg,dt),
                           **opts))
    comparisons = {}
    for name in ("exact","band"):
        targets = {}
        for ratio in RULES:
            key = str(ratio)
            common = max(z[name]["options"][key]["N"] for z in output)
            floors = [floor(z[name],ratio,common) for z in output]
            minimum = I(min(point(v["minimum"]).lo for v in floors))
            targets[key] = dict(common=common,floors=floors,**budget(ratio,minimum))
        comparisons[name] = targets
    return dict(stations=output,comparisons=comparisons)


def run(folder,peaks):
    paths = [folder/"sides.json",*peaks]
    base,*extra = map(verified,paths)
    demand(all(v["passed"] for v in (base,*extra)), "upstream")
    rows = list(base["cases"])
    for data in extra:
        for z in data["cases"]:
            for tag in ("P","Q","joint"):
                rows.append(dict(delta=z["delta"],tag=tag,bounds=z["stations"][tag]["bounds"]))
    groups = []
    for label in sorted(set(z["delta"] for z in rows)):
        for seq in (("fixed_T",),("P","Q"),("joint",)):
            matches = [v for v in rows if v["delta"]==label and v["tag"] in seq]
            if not matches:
                continue
            demand(tuple(z["tag"] for z in matches)==seq, "window family")
            data = group(matches)
            groups.append(data)
            print(label,seq,[(name,k,v["common"],v["cap_per_station"])
                             for name,f in data["comparisons"].items() for k,v in f.items()])
    return dict(**provenance(SOURCES,paths),passed=True,groups=groups,panels=PANEL,
                half=fmt(W.lo),scale_error=fmt(SCALE.hi),buffer=fmt(BUFFER.hi),
                valley_outer=fmt(OUTER.hi),reference_A=AMIN,
                scope="Separate families by delta, station type, drift and ratio. Eight comparisons at most.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--peaks",type=Path,nargs="+")
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.input.resolve(),[p.resolve() for p in args.peaks or []])
    write(args.output,result)
