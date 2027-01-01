"""Locate the slope stencil with one spectral sample per bisection step.

The routine locate has no access to the infinite-chain reference points.
The certificate covers ideal re-equilibration, not a driven sweep.
"""
import argparse
from fractions import Fraction
from math import isfinite
from pathlib import Path

from ft_tc_deep_series import CODE, Long
from ft_tc_enclosure import I, S, ONE, fmt
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_low_signal import slope
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, power, box, pm, provenance
from ft_tc_scale_series import mid
from ft_tc_upper_join import verified


LEFT,RIGHT = ".5476",".5478"
PAD = "4e-9"
STEPS = 17
G_ERR = point("5e-10")
T_ERR = point("1e-7")
GAIN = point(".005")
BLUR = point(".0001")
MINIMUM = 10**14
SOURCES = (*CODE,"low_signal","deep_adapt")


def locate(measure):
    """The callback receives an exact requested g and returns a quadrature."""
    l,r,pad = map(Fraction,(LEFT,RIGHT,PAD))
    for _ in range(STEPS):
        m = (l+r)/2
        report = measure(m)
        if not isfinite(report):
            raise ValueError("missing outcome")
        if abs(report)>Fraction(1,200):
            r = m+pad
        else:
            l = m-pad
    return l,r


def certify(chart,t,n=MINIMUM):
    """One-sided error probabilities apply uniformly beyond the gray zone."""
    demand(n>=MINIMUM,"insufficient size")
    band = t+pm(T_ERR)
    u = chart.arc(band)
    section = chart.at(band)
    x = u["x"]
    g0 = u["g"]
    r = I(point(LEFT).lo,point(RIGHT).hi)
    gr = r+pm(G_ERR)
    demand(section.a[1][0].hi<0 and x.lo>0 and r.lo<g0.lo<=g0.hi<r.hi and
           band.lo>S//10 and band.hi<14*S//100,"bracket")
    distance = point(PAD)-G_ERR-T_ERR*I(slope(u).mag())
    w = I((distance/(8*power(I(gr.hi),3))).lo)
    # Expand the set of false outcomes to allow the thermal bridge smearing.
    hc = 4*I(gr.lo)*(point(".005")/(1+GAIN)-BLUR)
    hh = 4*I(gr.hi)*(point(".005")/(1-GAIN)+BLUR)
    dh = (band/n).sqrt()
    xmax = power(x.sqrt()+dh,2)
    # In the outward interval from the ordered minimum at coexistence,
    # D_coex(H) <= (H - sqrt(x))^2.
    B = -section.val(I(0,chart.cut.hi),2)
    demand(w.lo>0 and (ONE/(16*gr*gr)).hi<S and
           (hh*hh).hi<x.lo and xmax.hi<chart.cut.lo and
           B.lo>0 and (2*B*xmax*xmax).hi<S,"near minima")
    rates = [w*hc*hc/band,w*(x-hh*hh)/band,4*band*BLUR*BLUR]
    demand(min(a.lo for a in rates)*n>=56*S,"decay")
    gt = (ONE/(2*band)).exp()*(1+point("1e-20"))
    demand((n*rates[2]-ONE/(2*band)).lo>=56*S,"smoothing prefactor")
    # Beyond n, sqrt(N) exp(-rate N) decreases. Use the same tail for
    # all three events. The denominator is the *full* coherent lower bound.
    tail = power(point("-28").exp(),2)
    pc = tail*(2+gt*3/w.sqrt())
    ph = tail*(2+gt*6*hh*(n/band).sqrt())
    return dict(T=t,T_band=band,g_critical=g0,step_margin=distance,w=w,x=x,
                H_min=hc,H_max=hh,rate_low=rates[0],rate_high=rates[1],
                rate_smear=rates[2],low=I(pc.hi),high=I(ph.hi))


def run(folder):
    paths = [folder/name for name in ("series9.json","sides.json","infer.json")]
    data,sides,infer = map(verified,paths)
    demand(all(v["passed"] for v in (data,sides,infer)),"inputs")
    radius = (point(RIGHT)-point(LEFT))/2**(STEPS+1)+point(PAD)
    demand(radius.hi<point(infer["EG"]).lo and T_ERR.hi<point(infer["ET"]).lo,"design")
    rows = []
    error = I(0)
    for src,z,res in zip(data["rows"],data["cases"],infer["cases"],strict=True):
        c = Long(src)
        opt = res["grid"][res["best_index"]]
        step = point(opt["half_step"])
        demand(c.label==res["delta"]==z["delta"] and
               opt["options"][".05"]["ordered"] and opt["options"][".05"]["N"]>=MINIMUM,
               "rank resolution")
        for key in ("P","Q"):
            t = box(z[key]["T"])
            center = mid(t)
            demand((I((center-t).mag())+T_ERR).hi<point(infer["ET"]).lo,"temperature")
            for j in (-1,1):
                u = certify(c,center+j*step)
                error += STEPS*I(max(u["low"].hi,u["high"].hi))
                rows.append(dict(delta=c.label,station=key,sign=j,**pair(u)))
    combined = error+point(sides["sampling"]["any_error"])
    demand(len(rows)==8 and combined.hi<point("1e-6").lo,"joint budget")
    return dict(**provenance(SOURCES,paths),passed=True,rows=rows,min_N=MINIMUM,
                initial=[LEFT,RIGHT],pad=PAD,steps=STEPS,half_width=fmt(radius.hi),
                g_error=fmt(G_ERR.hi),T_error=fmt(T_ERR.hi),gain=fmt(GAIN.hi),
                stencil_shots=len(rows)*STEPS,stencil_failure=fmt(error.hi),
                joint_failure=fmt(combined.hi))


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data = run(args.input.resolve())
    print(data["stencil_failure"],data["joint_failure"])
    write(args.output,data)
