"""Two-temperature quantum Gibbs means at a single fixed coupling.

Joint sufficient size for 5% accuracy on the coherent photon density jump
and the latent heat after subtracting the zero-field spin background.
"""
import argparse
from pathlib import Path

from ft_tc_deep_bound import spin_zero, upper_log, extremes, G_TOL, T_TOL
from ft_tc_enclosure import I, S, ONE, ZERO, fmt
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, pm, power, provenance
from ft_tc_scale_series import mid
from ft_tc_strong_chart import Strong
from ft_tc_strong_peaks import CODE
from ft_tc_strong_size_kernel import lo, hi, RING, qtail, PI_ROOT, decay
from ft_tc_upper_join import verified

SOURCES = tuple(dict.fromkeys((*CODE,"strong_size_kernel","strong_size_mean",
                               "deep_bound","deep_series")))
A0 = 2000
TILT_FLOOR = 4
INWARD = point(".96")
TARGET = point(".05")
# Half-widths and relative lengths of the temperature secants.
TIMES = tuple(i*point("1e-8") for i in
              (*range(2,31,2),*range(32,101,4),*range(110,301,10),*range(320,601,20)))
FRACTIONS = tuple(point(k) for k in (".96","1.20","1.45","1.7","2","2.4"))


def bounds(chart,z):
    """All the derivative information is uniform on the same thermal strip."""
    v = z["bounds"]
    t,g,x,p,cut,c,cap,gap,tail = (box(v[k]) for k in
        ("t","g","x","p","cut","c","cap","gap","tail_t"))
    band = t+pm(cap)
    dom = I(0,cut.hi)
    s = chart.at(band)
    rt = s.val(dom,0,1)
    slopes = extremes(rt,rt+dom*s.val(dom,1,1))
    heat = spin_zero(band,chart.d)[1]
    demand(min(t.lo,g.lo,c.lo,slopes.lo,heat.lo,gap.lo)>0 and band.lo>=9*S//100
           and chart.cut.pair()==cut.pair() and c.pair()==(-s.val(dom,2)).pair()
           and not (p-x/(16*g*g)).sign() and not (box(z["Q"])-t*x*s.val(x,0,1)).sign(),
           "coexistence or local derivatives")
    return dict(t=t,g=g,M=ONE/(16*g*g),x=x,p=p,q=box(z["Q"]),s=s,c=c,
                U=lo(cut/x),cap=lo(cap),gap=lo(gap),tail=hi(tail),
                r=lo(slopes),L=hi(slopes),heat=heat)


def uniform_mass(E,chi,U,far):
    """Bounds on sqrt(A) times the integral in v, after subtracting min D."""
    a = A0*ONE
    zmax = ONE+E/2
    top = zmax+2/a.sqrt()
    if far.lo<=0 or top.hi>=U.lo or E.hi>=S//5:
        return None
    # One of the two competing wells is exponentially suppressed everywhere
    # along every secant, including its closest approach to coexistence.
    c,h = point(".97"),point(".93")
    cold = PI_ROOT/(2*c)+decay(h*TILT_FLOOR)*PI_ROOT/(2*h)
    hot = decay(TILT_FLOOR*ONE)*PI_ROOT/(2*(c*c-E).sqrt())+PI_ROOT/(2*h)
    upper = 2*(I(max(cold.hi,hot.hi))+2*qtail((a*(1-c)/4).sqrt())
               +qtail((a/2).sqrt()*(1-h))+qtail((a*far*U).sqrt())/far.sqrt())
    w = (chi+E).sqrt()
    normal = (PI_ROOT-2*qtail(2*w))/w
    h = (chi*top+E).sqrt()
    ordered = (PI_ROOT-2*qtail(2*h))/(h*top.sqrt())
    return I(min(normal.lo,ordered.lo),upper.hi)


def pressure(v,band,om,E,far):
    """One common affine free-energy correction for the two secant axes."""
    mass = uniform_mass(E,hi(v["c"])/lo(v["c"]),v["U"],far)
    if mass is None:
        return None
    # sqrt(2/pi)/(4 g x0 sqrt(b)) cancels at fixed actual coupling.
    gtf = hi((om/(2*band)).exp()*RING)
    y = lo(om/band)
    centroid = lo(y/(1-(-y).exp()))
    pref = band/om.sqrt()*mass
    ratio = hi(gtf*hi(pref)/(centroid*lo(pref)))
    B = hi(band*upper_log(ratio))
    return B,mass,ratio


def placement(v,drift):
    """Offsets are from the true anchor. Instrument errors are from the request."""
    if drift:
        t,g = mid(v["t"]),mid(v["g"])
        dg = G_TOL+I((v["g"]-g).mag())
        dt = T_TOL+I((v["t"]-t).mag())
        err = T_TOL
    else:
        t,g,dg,dt,err = v["t"],v["g"],ZERO,ZERO,ZERO
    h = v["g"]
    dM = hi(dg*(2*h+dg)/(16*h*h*power(h-dg,2)))
    return dict(target_T=t.pair(),target_g=g.pair(),T_device=fmt(err.hi),
                g_device=fmt(G_TOL.hi if drift else 0),T_offset=fmt(dt.hi),
                g_offset=fmt(dg.hi),M_offset=fmt(dM.hi))


def trial(v,settings,tau,fraction):
    """Solve the four error inequalities explicitly, then recheck at integer N."""
    dt,err,dM = [point(settings[k]) for k in ("T_offset","T_device","M_offset")]
    x,M,t,b = v["x"],v["M"],v["t"],lo(v["c"])
    L,r = v["L"],v["r"]
    margin = lo(tau-dt-dM/r)
    if margin.lo<=0:
        return None
    s = lo(margin*fraction)  # away from coexistence, for the upper heat gap
    si = lo(margin*INWARD)  # towards coexistence, for the lower heat gap
    eta = lo(margin*r*INWARD/(M+dM))
    d = tau+dt+I(max(s.hi,si.hi))
    if d.hi>v["cap"].lo:
        return None
    band,om = t+pm(d),ONE+pm(eta)
    shift = hi(eta*(M+dM))
    weak = I(min(((tau-dt-si)*r-dM).lo,((tau-dt)*r-shift-dM).lo))
    demand(min(weak.lo,om.lo,s.lo,si.lo,eta.lo)>0,"one-sided secants")
    # Each secant changes only one control. Do not add the two excursions.
    w = I(max((d*L).hi,((tau+dt)*L+shift).hi))+dM
    loss = I(max((d*v["tail"]).hi,((tau+dt)*v["tail"]+shift).hi))+dM
    E = hi(2*w/(b*x*x))
    far = lo(2*(v["gap"]-loss)/(b*x*x))
    level = pressure(v,band,om,E,far)
    if level is None:
        return None
    B,mass,ratio = level
    p,q = v["p"],v["q"]
    dy = ((tau+dt)*L+dM+shift/2)/(b*x)
    ph = p+pm(x*dM)+I(0,((M+dM)*dy).hi)
    # Only the hot-side temperature secant involves a nonzero saddle.
    yt = I(x.lo,(x+(d*L+dM)/(b*x)).hi)
    avg = I(x.lo,(x+((tau+dt+s/2)*L+dM)/(b*x)).hi)
    rt = v["s"].val(yt,0,1)
    excess = I(-(((tau+dt)*L+dM)*yt).hi,0)+(t+tau+pm(dt))*avg*rt
    heat = v["heat"]
    therm = I(-(si*heat*band/band).hi,(s*heat*band/band).hi)
    latent = excess+therm+pm(2*err*heat)
    e = hi(B/eta)
    qpen = I(-(2*B*(1+band/si)).hi,(2*B*(1+band/s)).hi)
    # Lower/upper photon errors and lower/upper energy errors.
    room = [lo(ph-(1-TARGET)*p),lo((1+TARGET)*p-ph),
            lo(latent-(1-TARGET)*q),lo((1+TARGET)*q-latent)]
    if min(z.lo for z in room)<=0:
        return None
    costs = (2*e+1,e+1,hi(-qpen),hi(qpen))
    needed = [-(-z.hi//m.lo)+1 for z,m in zip(costs,room,strict=True)]
    min_n = max(10**6,-(-(2*A0*band).hi//(b*x*x*x).lo)+1,
                -(-(TILT_FLOOR*band).hi//(x*weak).lo)+1)
    n = max(min_n,*needed)
    demand((n*b*x*x*x/(2*band)).lo>=A0*S and
           (n*x*weak/band).lo>=TILT_FLOOR*S,"integral regime")
    photons = ph+I(-costs[0].hi,costs[1].hi)/n
    heat_gap = latent+qpen/n
    raw = excess+therm+qpen/n+2*(tau+pm(err))*heat
    ep,eq = (photons/p-1).mag(),(heat_gap/q-1).mag()
    demand(max(ep,eq)<TARGET.lo,"relative error")
    return dict(N=n,tau=fmt(tau.lo),s=fmt(s.lo),s_in=fmt(si.lo),eta=fmt(eta.lo),
                fraction=fmt(fraction.lo),weak=fmt(weak.lo),
                Y=photons.pair(),Q=heat_gap.pair(),raw_U=raw.pair(),
                relative_P=fmt(ep),relative_Q=fmt(eq),N_floor=min_n,
                component_N=needed,band=band.pair(),E=fmt(E.hi),far=fmt(far.lo),
                mass=mass.pair(),prefactor=fmt(ratio.hi),penalty=fmt(B.hi),
                photon_saddle=ph.pair(),energy_saddle=excess.pair(),
                thermal_pad=therm.pair(),heat=heat.pair(),secant_Rt=rt.pair())


def solve(v,drift):
    setting = placement(v,drift)
    options = []
    best = None
    for tau in TIMES:
        results = []
        for f in FRACTIONS:
            u = trial(v,setting,tau,f)
            if u is not None and (best is None or u["N"]<best["N"]):
                best = u
            results.append(None if u is None else u["N"])
        options.append(results)
    demand(best is not None,"no joint design")
    # Retain both refinement grids. Neither certifies a continuum optimum.
    coarse = best
    refined = []
    for dt,df in ((".06",".08"),(".015",".02")):
        t0,f0 = point(best["tau"]),point(best["fraction"])
        times = [t0*(1+i*point(dt)) for i in range(-3,4)]
        fractions = [f0+i*point(df) for i in range(-3,4)]
        rows = []
        for t in times:
            values = []
            for f in fractions:
                u = trial(v,setting,t,f)
                if u is not None and u["N"]<best["N"]:
                    best = u
                values.append(None if u is None else u["N"])
            rows.append(values)
        refined.append(dict(times=[fmt(z.lo) for z in times],
                            fractions=[fmt(z.lo) for z in fractions],grid_N=rows))
    return dict(**setting,grid_N=options,coarse=coarse,refined=refined,best=best)


def run(folder):
    paths = [folder/k for k in ("peaks9.json","moments9.json")]
    peaks,moments = map(verified,paths)
    demand(peaks["passed"] and peaks["order"]==moments["order"]==9,"strong inputs")
    cases = []
    for row in peaks["cases"]:
        c = Strong(moments,row["delta"])
        data = {}
        for tag in ("P","Q","joint"):
            v = bounds(c,row["stations"][tag])
            rec = dict(exact=solve(v,False),drift=solve(v,True))
            data[tag] = rec
            print(c.label,tag,[(k,q["best"]["N"],q["best"]["tau"]) for k,q in rec.items()])
        cases.append(dict(delta=c.label,stations=data))
    return dict(**provenance(SOURCES,paths),passed=True,cases=cases,A_min=A0,
                tilt_floor=TILT_FLOOR,inward=fmt(INWARD.lo),
                target=fmt(TARGET.lo),times=[fmt(z.lo) for z in TIMES],
                fractions=[fmt(z.lo) for z in FRACTIONS],
                scope="Exact finite quantum thermal means. One fixed g, two temperatures, zero-field subtraction.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.input.resolve())
    write(args.output,result)
