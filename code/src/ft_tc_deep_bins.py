"""Actual equilibrium quadrature windows, without a Fock or static-mode cutoff.

Bounds on spectral measurements of (a+a†)/(2 sqrt N).  No conclusion about
the number of local maxima follows from comparing finite-width windows.
"""
import argparse
from math import comb
from pathlib import Path

from ft_tc_deep_series import CODE, Long, LABELS
from ft_tc_enclosure import I, ONE, ZERO, S, fmt
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, power, provenance, pm, box
from ft_tc_upper_join import verified

W = point(".1")
P_IN = point(".098")
V_OUT = point(".102")
BUFFER = point(".001")
SCALE_ERR = point(".0005")
T_ERR,G_ERR = point("1e-8"),point("2e-11")
VALLEY = (ONE/3).sqrt()
RING = ONE+point("1e-20")
PANELS = 256
STEP = 10**11
SOURCES = (*CODE,"deep_bins")


def detuned_bins(xi):
    """H=(g'/g) phi/Phi. Include calibration of the physical detector scale."""
    rho = ONE+pm(SCALE_ERR)
    demand(xi.lo>0 and W.hi*2<(ONE-VALLEY).lo,"detector")
    for center in (ZERO,ONE):
        for sign in (-1,1):
            inside = xi*((center+sign*W)*rho-sign*BUFFER)
            demand((sign*(inside-center)-P_IN).lo>0,"shrunken peak")
    for sign in (-1,1):
        edge = xi*((VALLEY+sign*W)*rho+sign*BUFFER)
        demand((sign*(edge-VALLEY)-V_OUT).hi<0,"enlarged valley")


def ring_bound():
    """Uniform bound on Tr K^N / lambda^N for N>=10^6 and T>=0.1."""
    # e^4 <100. 100 blocks of length 100 already suffice.
    demand(point("4").exp().hi<100*S and 2*99**100<100**100 and
           100*10**20<2**100 and 100*100<=10**6-1,"positive transfer")


def envelope(c,z,dt,dg):
    """Uniform costs relative to f(T',0), even when the ordered well is lower."""
    t,g,x,p = [box(z[k]) for k in ("T","g","x","P")]
    actual = t+pm(dt)
    xi = ONE+pm(dg)/g
    detuned_bins(xi)
    demand(actual.lo>=point(".1").hi and actual.hi<=point(".14").lo
           and not (p-x/(16*g*g)).sign() and (1+P_IN).hi<(c.cut/x).sqrt().lo
           and (VALLEY+V_OUT).hi<S,"local field and response")
    domain = I(0,c.cut.hi)
    r = c.at(t)
    demand(not r.val(x,1).sign() and not (r.val(x)-1/(16*g*g)).sign(),"equal wells")
    curvature = -r.val(domain,2)
    rt = c.at(actual).val(domain,0,1)
    ld = curvature*power(x,3)/(2*actual)
    lo,hi = I(ld.lo),I(ld.hi)
    drift = I(((p*I((1/(xi*xi)-1).mag())+x*I(rt.mag())*dt)/actual).hi)
    # alpha(T')=R(T',0). The same gap covers x>=cut by the global certificates.
    zero_margin = lo-drift
    a = lo/4-drift
    b = 9*lo*power(ONE+(ONE/2).sqrt(),2)/20
    demand(min(a.lo,b.lo,zero_margin.lo)>0,"far-field and Gaussian bounds")
    # K below includes the GT factor exp(1/(2T')), sqrt(pi) < 2.
    gt = I((ONE/(2*actual)).exp().hi)*RING
    k = I((2*gt*(1/a.sqrt()+2/b.sqrt())).hi)
    penalty = I((drift+5*drift*drift/lo).hi)
    noise = I((4*actual*p*BUFFER*BUFFER).lo)
    demand(noise.lo>0 and (2*p*BUFFER*BUFFER).lo>=noise.hi,"smoothing exponents")
    return dict(T=actual,xi=xi,curvature=curvature,Rt=rt,lo=lo,hi=hi,drift=drift,
                zero_margin=zero_margin,a=a,b=b,gt=gt,K=k,F=penalty,gamma=noise)


def costs(center,half,env,peak,n=PANELS):
    """Outward piecewise-constant envelopes, integrated with physical widths."""
    demand(n>0 and half.lo==half.hi and half.lo>0,"panels")
    spread = env["drift"]
    values = []
    for i in range(n):
        y = center+half*I((2*i-n)*S,(2*i+2-n)*S)/n
        u = y*y
        shape = u*(1-u)*(1-u)
        if peak:
            values.append(I((env["hi"]*shape+spread*u).hi))
        else:
            values.append(I((env["lo"]*shape-spread*u).lo))
    return values


def integral(rates,w,n):
    return sum(((-n*v).exp() for v in rates),ZERO)*w*2/len(rates)


def profiles(env,panels=PANELS):
    central = costs(ZERO,P_IN,env,True,panels)
    side = costs(ONE,P_IN,env,True,panels)
    valley = costs(VALLEY,V_OUT,env,False,panels)
    p = I(max(v.hi for v in central+side))
    q = I(min(v.lo for v in valley))
    demand(env["gamma"].lo-env["F"].hi>q.hi>p.hi>0,"contrast rates")
    return central,side,valley,p,q


def at_size(n,env,functions):
    """Unnormalized bounds after removing the common real-coordinate factor."""
    central,side,valley,p,q = functions
    demand(n>=10**6 and n*env["gamma"].lo>=64*S,"Gaussian tail scale")
    i0,i1 = [integral(v,P_IN,n) for v in (central,side)]
    iv = integral(valley,V_OUT,n)
    total = env["K"]*(env["F"]*n).exp()/I(n*S).sqrt()
    tail = 2*power(point("-16").exp(),4)*total
    peak = I(min(i0.lo,i1.lo))-tail
    trough = env["gt"]*iv+tail
    demand(peak.lo>0 and trough.lo>0,"resolution")
    return dict(N=n,central_integral_lower=fmt(i0.lo),side_integral_lower=fmt(i1.lo),
                valley_integral_upper=fmt(iv.hi),smearing_upper=fmt(tail.hi),
                total_upper=fmt(total.hi),peak_probability_lower=fmt((peak/total).lo),
                valley_probability_upper=fmt((trough/(i0+2*i1)).hi),
                ratio_lower=fmt((peak/trough).lo))


def peak_floor(n,env):
    """A probability floor for every peak, uniform in N (or N up to 2*n)."""
    coeff = env["hi"]*power(1+P_IN,2)*power(2+P_IN,2)
    demand((2*n*coeff*P_IN*P_IN).lo>=S,"local Gaussian width")
    # For exact coexistence the exponential loss vanishes identically.
    rate = env["F"]+env["drift"]*power(1+P_IN,2)
    loss = rate*(2*n)
    floor = (2*(-ONE/2-loss).exp()/((2*coeff).sqrt()*env["K"])
             -2*power(point("-16").exp(),4))
    demand(floor.lo>0,"vanishing probability bound")
    return dict(N_min=n,N_max=None if not rate.hi else 2*n,lower=fmt(floor.lo),
                rate_upper=fmt(rate.hi))


def counting(minimum):
    """Eight preassigned adjacent pairs at two settings of one field.

    Count the first 256 hits in each pair, with a cap on shots at each
    setting. An insufficient hit count gives no positive declaration.
    """
    cap,hits,k = 400000,256,150
    floor = point(".00092")
    demand(minimum.lo>=floor.hi and cap*floor.lo>hits*S,"counting budget")
    # Under the null of no advantage the paired hit has p<=1/2.
    # If the contrast is at least two, that probability is >=2/3.
    false = 8*sum(comb(hits,j) for j in range(k,hits+1))
    miss = 8*sum(comb(hits,j)*2**j for j in range(k))
    mu = cap*floor
    short = 8*(-power(mu-hits,2)/(2*mu)).exp()
    fp = ONE*false/2**hits
    fn = ONE*miss/3**hits+short
    demand(max(fp.hi,fn.hi)<point(".03").lo,"family error budget")
    return dict(per_station=cap,hits_per_pair=hits,declare_at=k,pairs=8,
                minimum_peak=fmt(floor.lo),shortage_upper=fmt(short.hi),
                false_upper=fmt(fp.hi),miss_with_shortage_upper=fmt(fn.hi))


def certify(c,z,dt,dg):
    env = envelope(c,z,dt,dg)
    tab = profiles(env)
    # Search an integer grid in N. Every displayed threshold must then pass
    # the independent all-larger-N argument based on the two extreme rates.
    def check(j):
        return at_size(j*STEP,env,tab)
    l = max(1,-(-64*S//(env["gamma"].lo*STEP)))
    h = 80*S//(env["hi"].hi*STEP)
    demand(l<h and point(check(l)["ratio_lower"]).lo<2*S
           and point(check(h)["ratio_lower"]).lo>2*S,"contrast bracket")
    while l+1<h:
        j = (l+h)//2
        if point(check(j)["ratio_lower"]).lo>=2*S:
            h = j
        else:
            l = j
    witness = check(h)
    demand(point(witness["ratio_lower"]).lo>=2*S,"contrast witness")
    p,q = tab[-2:]
    return dict(T_error=fmt(dt.hi),g_error=fmt(dg.hi),envelope=pair(env),
                peak_rate_max=fmt(p.hi),valley_rate_min=fmt(q.lo),
                witness=witness,peak_floor=peak_floor(witness["N"],env))


def run(folder):
    path = folder/"series9.json"
    d = verified(path)
    demand(d["passed"] and d["order"]==9 and
           [row["delta"] for row in d["rows"]]==list(LABELS),"long-arc input")
    ring_bound()
    cases = []
    floor = ONE
    for row,case in zip(d["rows"],d["cases"],strict=True):
        c = Long(row)
        demand(c.label==case["delta"] and c.cut.pair()==[case["cut"]]*2,"chart")
        stations = {}
        for tag in ("P","Q"):
            z = case[tag]
            exact = certify(c,z,ZERO,ZERO)
            allowed = certify(c,z,T_ERR,G_ERR)
            floor = I(min(floor.lo,point(exact["peak_floor"]["lower"]).lo))
            demand(exact["witness"]["N"]<=allowed["witness"]["N"],"parameter drift")
            stations[tag] = dict(**{k:z[k] for k in ("g","T","phi")},
                                 exact=exact,detuned=allowed)
            print(c.label,tag,exact["witness"]["N"],allowed["witness"]["N"],flush=True)
        cases.append(dict(delta=c.label,stations=stations))
    return dict(**provenance(SOURCES,[path]),passed=True,panels=PANELS,size_step=STEP,
                scope="Equilibrium finite-ring spectral quadrature windows only.",
                counting_exact_only=counting(floor),
                detector=pair(dict(half=W,scale_error=SCALE_ERR,buffer=BUFFER,
                                   inner=P_IN,outer=V_OUT,valley=VALLEY,ring=RING)),
                cases=cases)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",required=True,type=Path)
    cli.add_argument("--output",required=True,type=Path)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
