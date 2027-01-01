"""Finite-N bounds for two readings straddling a thermal first-order inlet.

Only the equilibrium model and thermal pressure enter. Neither a static
probability ansatz nor a Fock cutoff nor sample noise is assumed here.
"""
import argparse
from pathlib import Path

from ft_tc_deep_series import Long, CODE
from ft_tc_enclosure import I, S, ONE, Jet, fmt
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, box, pm
from ft_tc_scale_field import provenance
from ft_tc_scale_series import root, mid, intersect
from ft_tc_upper_join import verified

# Independent calibration errors. g is set once and then held fixed.
G_TOL = point("5e-13")
T_TOL = point("2.5e-10")
BASE_N = 10**14
SETTINGS = {
    "0.40005": ((".547698617635",".12553725002"),(".547680479675",".13143812173")),
    "0.4001": ((".547710012403",".12555214594"),(".547695464477",".13042090648")),
}
TAUS = tuple(point(str(i)+"e-9") for i in
             (2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,20,22,25,28,30,35,40,45,50,60,70,80))
TARGETS = (".01",".02",".05")
SOURCES = (*CODE,"deep_bound")


def spin_zero(t,d):
    """Internal energy density at h=0, and d/dT of that energy."""
    u = Jet(t,ONE)
    beta = u.inv()
    w = (-beta*(point(".8")+d)/2).exp()
    v = (-beta*d).exp()
    lam = 1+2*w*w/(1-v+((1-v)*(1-v)+4*w*w).sqrt())
    dlog = lam.d/lam.v
    ddlog = lam.dd/lam.v-dlog*dlog
    energy = -point(".2")-d/2+t*t*dlog
    curvature = 2*dlog+t*ddlog
    return energy,t*curvature


def anchor(chart,peak,setting):
    """Enclose each actual coexistence point for all allowed calibrations."""
    g0,t0 = map(point,setting)
    g = g0+pm(G_TOL)
    span = t0+pm(point("5e-8"))
    demand(chart.at(span).a[1][0].hi<0 and
           g.lo<=box(peak["g"]).lo<=box(peak["g"]).hi<=g.hi,"peak setting")
    def slope(t):
        z = chart.arc(t)
        return -8*z["g"]*z["g"]*z["g"]*z["Mt"]
    f = lambda t:chart.arc(t)["g"]-g
    demand(f(I(span.lo)).lo>0 and f(I(span.hi)).hi<0,"g bracket")
    t = root(span,f,slope)
    z = chart.arc(t)
    for k in ("P","Q"):
        z[k] = intersect(z[k],chart.arc(mid(t))[k]+z[k+"t"]*(t-mid(t)))
    return dict(g0=g0,t0=t0,T=t,g=g,M=1/(16*g*g),x=z["x"],P=z["P"],Q=z["Q"],
                t_offset=I((t-t0).mag())+T_TOL)


def upper_log(u):
    """Smallest hundredth s with exp(s)>=u, in the tested range."""
    lo,hi = 0,1200
    demand(u.hi>S and I(hi*S//100).exp().lo>u.hi,"prefactor")
    while lo+1<hi:
        m = (lo+hi)//2
        if I(m*S//100).exp().lo>=u.hi:
            hi = m
        else:
            lo = m
    return I(hi*S//100)


def extremes(x,y):
    return I(min(x.lo,y.lo),max(x.hi,y.hi))


def pressure(chart,z,tau):
    """Uniform relative partition integral on the two secant axes."""
    g,m,t,x,off = (z[k] for k in ("g","M","T","x","t_offset"))
    demand(off.hi<tau.lo,"temperatures straddle coexistence")
    h = tau-off
    s = h*97/100  # auxiliary temperature displacement for energy
    dt = tau+off+s
    band = t+pm(dt)
    section = chart.at(band)
    dom = I(0,chart.cut.hi)
    curvature = -section.val(dom,2)
    rt,rx = section.val(dom,0,1),section.val(dom,1,1)
    grad = extremes(rt,rt+dom*rx)
    b,B = I(curvature.lo),I(curvature.hi)
    r,R = I(grad.lo),I(grad.hi)
    demand(b.lo>0 and r.lo>0 and section.a[1][0].hi<0,"small-field derivatives")
    eta = h*r/m*97/100  # auxiliary change of omega for photon density
    om = ONE+pm(eta)
    demand((h*r-eta*m).lo>0 and (s-h).hi<0 and om.lo>0,"bias margins")
    # y is either the cold R maximum or the hot minimizer of D.
    cold_move = dt*I(rx.mag())/b
    hot_move = (dt*R+eta*m)/(b*x)
    dy = I(max(cold_move.hi,hot_move.hi))
    y0,y1 = I((x-dy).lo),I((x+dy).hi)
    # The small normal gap at coexistence is at least b x^2/2.
    gap = b*x*x/2-dt*R-eta*m
    demand(y0.lo>0 and 3*y1.hi<2*chart.cut.lo and
           (gap-b*y0*y0/8).lo>0,"far-field Gaussian")
    # Upper quadratic constants at a minimizing well.
    cold = B*x*x/2+dt*R+eta*m
    hot = 5*y1*(3*B*y1/4+B*dy+dt*I(rx.mag()))
    C = I(max(cold.hi,hot.hi))
    # Lower integral from one interval of radius sqrt(T/(NC)).
    demand((BASE_N*C*y0-25*band).lo>0,"minimum N for integration")
    lower = 37*band/(200*g*(om*C).sqrt())
    upper = 7*band/(4*g*(om*b).sqrt()*y0)
    log_ratio = upper_log(I(upper.hi)/I(lower.lo))
    # Uniform Doeblin contraction for the ferromagnetic path kernel, all h.
    # If beta<=12, exp(.4 beta)<128 and Tr K/lambda<=exp(.2 beta)<12.
    demand(band.inv().hi<12*S and point("4.8").exp().hi<128*S and
           point("2.4").exp().hi<12*S and BASE_N>128*80 and 12*10**20<2**80,
           "spin trace remainder")
    # Golden-Thompson kinetic upper bound; coherent state Jensen lower bound.
    error = I((om/2+band*(log_ratio+point("1e-20"))).hi)
    # Derivative bounds for the ordered phase, up to an additional displacement s.
    yt = I(x.lo,(x+dt*R/(b*x)).hi)
    kb = section.val(yt,0,1)
    heat = spin_zero(band,chart.d)[1]
    demand(heat.lo>0 and kb.lo>0,"heat")
    # Photon upper secant only uses the center T, omega-eta.
    change = m*((tau+off)*R+eta*m/2)/(b*x)
    # Energy at a hot center uses the entropy envelope and the min D bound.
    th = t+I(h.lo,(tau+off).hi)
    dhot = I(-((tau+off)*yt*R).hi,0)
    averaged_x = I(x.lo,(x+(tau+off+s/2)*R/(b*x)).hi)
    excess = dhot+th*averaged_x*kb
    # Averaged smooth f0' over a one-sided interval, on both sides combined.
    spin = I((band*heat*s/band).hi)
    drift = 2*T_TOL*I(heat.hi)
    # Optional raw energy (no subtraction) incurs the full smooth heat gain.
    thermal = 2*(tau+pm(T_TOL))*heat
    return dict(tau=tau,eta=eta,secant=s,band=band,b=b,B=B,r=r,R=R,dy=dy,
                y0=y0,y1=y1,far_margin=gap-b*y0*y0/8,C=C,
                lower=I(lower.lo),upper=I(upper.hi),logratio=log_ratio,
                penalty=error,P_drift=I(change.hi),Q_ordered=excess,
                Q_secant=spin,Q_calibration=drift,Q_smooth=thermal)


def estimate(z,w,n):
    """Contain observed gaps after correcting only known analytic backgrounds."""
    demand(type(n) is int and n>=BASE_N,"N outside certificate")
    penalty = w["penalty"]/n
    e = penalty/w["eta"]
    # A one-sided photon secant, normal density >=0. The Bose correction
    # and the quadrature estimator are both within 1/N of this difference.
    lo = (z["P"]-2*e-ONE/n).lo
    hi = (z["P"]+w["P_drift"]+e+ONE/n).hi
    # Bound the net free-energy and entropy errors at two temperatures.
    s = w["secant"]
    heat_pad = 2*penalty*(1+w["band"]/s)+w["Q_secant"]
    corrected = w["Q_ordered"]+pm(heat_pad+w["Q_calibration"])
    raw = w["Q_ordered"]+pm(heat_pad)+w["Q_smooth"]
    return dict(P=I(lo,hi),Q=corrected,raw_U=raw)


def relative(z,data):
    return {key:I((data[key]/z[key]-1).mag()) for key in ("P","Q")}


def required(z,w,tol):
    # Return a sufficient power-of-ten bracket followed by monotone bisection.
    def passes(n):
        return max(y.hi for y in relative(z,estimate(z,w,n)).values())<tol.lo
    high = 10**21
    if not passes(high):
        return None
    l = BASE_N-1
    while high-l>1:
        m = (l+high)//2
        if passes(m):
            high = m
        else:
            l = m
    return high


def solve(chart,case):
    outputs = {}
    for tag,setting in zip(("P","Q"),SETTINGS[chart.label],strict=True):
        z = anchor(chart,case[tag],setting)
        opts = []
        for tau in TAUS:
            w = pressure(chart,z,tau)
            thresholds = {t:required(z,w,point(t)) for t in TARGETS}
            opts.append(dict(**pair(w),sufficient=thresholds))
        best = {}
        for t in TARGETS:
            choices = [(w["sufficient"][t],j) for j,w in enumerate(opts) if w["sufficient"][t]]
            n,i = min(choices)
            w = pressure(chart,z,TAUS[i])
            interval = estimate(z,w,n)
            best[t] = dict(n=n,index=i,tau=fmt(TAUS[i].lo),range=pair(interval),
                           relative=pair(relative(z,interval)))
        series = []
        for n in (10**14,10**15,10**16,2*10**16,3*10**16,5*10**16,10**17,10**18):
            scores = []
            for i,w in enumerate(opts):
                m = {k:box(v) for k,v in w.items() if k!="sufficient"}
                gaps = estimate(z,m,n)
                errs = relative(z,gaps)
                scores.append((max(v.hi for v in errs.values()),i,pair(gaps),pair(errs)))
            _,i,gaps,errors = min(scores)
            series.append(dict(n=n,index=i,tau=fmt(TAUS[i].lo),range=gaps,relative=errors))
        outputs[tag] = dict(anchor=pair(z),options=opts,best=best,series=series)
    return dict(delta=chart.label,stations=outputs)


def run(folder):
    source = folder/"series9.json"
    data = verified(source)
    demand(data["passed"] and len(data["rows"])==2,"slices")
    cases = [solve(Long(row),z) for row,z in zip(data["rows"],data["cases"],strict=True)]
    for z in cases:
        a,b = [z["stations"][tag]["best"][".02"]["range"] for tag in ("P","Q")]
        demand(box(a["P"]).lo>box(b["P"]).hi and box(a["Q"]).hi<box(b["Q"]).lo,"separation")
    return dict(**provenance(SOURCES,[source]),passed=True,cases=cases,
                minimum_N=BASE_N,setting_g=fmt(G_TOL.hi),setting_T=fmt(T_TOL.hi),
                scope="Uniform sufficient N, fixed grid, exact Gibbs means. No sampling noise.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.input.resolve())
    for z in result["cases"]:
        for k,row in z["stations"].items():
            print(z["delta"],k,[(r["tau"],r["n"]) for r in row["best"].values()])
    write(args.output,result)
