"""Finite-N quadrature windows anchored at T=1/8. No peak-location premise."""
import argparse
from pathlib import Path

from ft_tc_deep_bins import (CODE, RING, VALLEY, W, PANELS, costs, integral,
                             peak_floor, ring_bound)
from ft_tc_enclosure import I, ONE, S, ZERO, fmt
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, power, pm, provenance
from ft_tc_upper_join import verified

T = point(".125")
SCALE = point(".005")
BUFFER = point(".0075")
INNER,OUTER = point(".086"),point(".114")
SLICES = ("0.40005","0.3995","0.3985")
STEPS = (10**10,10**8,10**7)
DRIFT = (point("2e-11"),point("1e-9"),point("1e-9"))
TEMP_ERRORS = (point("2e-14"),point("1e-12"),point("1e-11"))
BAND_ERRORS = {"0.3995": point("2.5e-7"), "0.3985": point("1e-6")}


def calibration(xi):
    rho = ONE+pm(SCALE)
    for sign in (-1,1):
        for center in (ZERO,ONE):
            x = xi*((center+sign*W)*rho-sign*BUFFER)
            demand((sign*(x-center)-INNER).lo>0,"inside")
        x = xi*((VALLEY+sign*W)*rho+sign*BUFFER)
        demand((sign*(x-VALLEY)-OUTER).hi<0,"outside")


def setup(vals,dg,dt=ZERO,rt=None):
    x,p,g,cut,rxx,kappa = (box(vals[k]) for k in ("x","P","g","cut","Rxx","kappa"))
    demand(rxx.hi<0 and kappa.lo>0 and x.lo>0 and p.lo>0 and
           not (p-x/(16*g*g)).sign() and (x*power(1+INNER,2)).hi<cut.lo,
           "coexistence and window support")
    xi = ONE+pm(dg)/g
    calibration(xi)
    actual = T+pm(dt)
    # Each spin entropy per site is in [0, log 2]. Their difference in
    # absolute value is at most log 2, not twice this. No field cutoff.
    demand(actual.lo>=point(".1").hi and actual.hi<=point(".14").lo
           and point(".7").exp().lo>2*S,"entropy")
    thermal = I((point(".7")*dt/actual).hi) if rt is None else ZERO
    span = -rxx*power(x,3)/(2*actual)
    lo,hi = I(span.lo),I(span.hi)
    coupling = I((p*I((1/(xi*xi)-1).mag())/actual).hi)
    # With a full band certificate, use the local temperature derivative.
    # The exterior R margin then holds on the entire band independently.
    change = coupling if rt is None else coupling+I((x*I(rt.mag())*dt/actual).hi)
    # Unlike the thermal-peak inputs the distal field is certified at
    # R <= M-kappa, where M is the optimum, not necessarily at R < alpha.
    a = lo/4-change
    far = I((kappa*x/actual-coupling).lo)
    minimum_y2 = I((cut/x).lo)
    demand(min(a.lo,far.lo)>0 and minimum_y2.lo>S,"far field")
    b = 9*lo*power(1+(ONE/2).sqrt(),2)/20
    gt = I((RING*(ONE/(2*actual)).exp()).hi)
    noise = I((4*actual*p*BUFFER*BUFFER).lo)
    return dict(lo=lo,hi=hi,drift=change,a=a,b=b,far=far,minimum_y2=minimum_y2,
                gt=gt,gamma=noise,thermal=thermal,
                F=I((thermal+change+5*change*change/lo).hi))


def whole(env,n):
    """Core Gaussians plus an explicit exterior tail at all N>=n."""
    # For z>=64 an upper bound exp(-64) avoids needlessly large exponents.
    z = min((n*env["far"]*env["minimum_y2"]/2).lo,64*S)
    tail = (2/env["far"]).sqrt()*power((-I(z)/4).exp(),4)
    c = 1/env["a"].sqrt()+2/env["b"].sqrt()+tail
    return I((2*env["gt"]*c).hi)


def check(vals,dg,step,dt=ZERO,rt=None):
    env = setup(vals,dg,dt,rt)
    peaks = [[y+env["thermal"] for y in costs(v,INNER,env,True)] for v in (ZERO,ONE)]
    valley = [y-env["thermal"] for y in costs(VALLEY,OUTER,env,False)]
    pmax = max(y.hi for row in peaks for y in row)
    vmin = min(y.lo for y in valley)
    demand(env["gamma"].lo-env["F"].hi>vmin>pmax>0,"size monotonicity")

    def witness(j):
        n = j*step
        demand(n>=10**6 and n*env["gamma"].lo>=64*S,"noise")
        ip = [integral(r,INNER,n) for r in peaks]
        iv = integral(valley,OUTER,n)
        k = whole(env,n)
        mass = k*(n*env["F"]).exp()/I(n*S).sqrt()
        err = 2*power(point("-16").exp(),4)*mass
        ratio = (I(min(y.lo for y in ip))-err)/(env["gt"]*iv+err)
        return dict(N=n,peak_integral_lower=[fmt(y.lo) for y in ip],
                    valley_integral_upper=fmt(iv.hi),K=fmt(k.hi),
                    total_upper=fmt(mass.hi),smearing_upper=fmt(err.hi),
                    ratio_lower=fmt(ratio.lo))
    left = -(-64*S//(env["gamma"].lo*step))
    right = 100*S//(env["hi"].hi*step)
    demand(10**6<=left*step<right*step and point(witness(right)["ratio_lower"]).lo>2*S,
           "search grid")
    left -= 1
    while left+1<right:
        trial = (left+right)//2
        if point(witness(trial)["ratio_lower"]).lo>=2*S:
            right = trial
        else:
            left = trial
    rec = witness(right)
    n = rec["N"]
    demand(point(rec["ratio_lower"]).lo>=2*S,"witness")
    # Use the same, slightly larger Gaussian constant as for the thermal
    # settings, explicitly checking the smaller inner width here.
    demand((2*n*env["hi"]*power(1+INNER,2)*power(2+INNER,2)*INNER*INNER).lo>=S,
           "Gaussian inset")
    # Second entropy penalty from the numerator of the probability floor.
    floor = peak_floor(n,dict(env,K=point(rec["K"]),F=env["F"]+env["thermal"]))
    return dict(g_error=fmt(dg.hi),T_error=fmt(dt.hi),grid_step=step,peak_rate_max=fmt(pmax),
                valley_rate_min=fmt(vmin),envelope=pair(env),witness=rec,peak_floor=floor)


def nominal(z,dg):
    """Reserve a calibration budget after rounding the detector and g."""
    out = {}
    for key in ("g","phi"):
        x = box(z[key])
        unit = S//10**12
        center = I(((x.lo+x.hi+unit)//(2*unit))*unit)
        allowance = dg if key=="g" else x*SCALE
        spare = allowance-I((x-center).mag())
        demand(spare.lo>0,"nominal interval too wide "+key)
        out[key] = dict(nominal=fmt(center.lo),extra_absolute_error=fmt(spare.lo))
    return out


def run(folder):
    files = [folder/name for name in ("slice.json","slice_refined.json","window.json",
                                      "slice_band.json","slice_far.json")]
    initial,fine,win,band,far = map(verified,files)
    demand(initial["passed"] and fine["passed"] and win["passed"] and
           point(initial["T"]).lo==T.lo==point(fine["T"]).lo,"fixed temperature")
    ring_bound()
    cases = []
    for label,step,dg,dt in zip(SLICES,STEPS,DRIFT,TEMP_ERRORS,strict=True):
        source = initial if label==SLICES[0] else fine
        row, = [v for v in source["cases"] if v["delta"]==label]
        z = dict(row["values"])
        if label==SLICES[0]:
            section, = win["sections"]
            demand(section["delta"]==label and point(section["cut"]).hi<=box(z["cut"]).lo,
                   "comparison cutoff")
            z["kappa"] = (box(z["M"])-box(z["alpha"])).pair()
        exact = check(z,ZERO,step)
        varied = check(z,dg,step)
        joint = check(z,dg,step,dt)
        demand(exact["witness"]["N"]<=varied["witness"]["N"]<=joint["witness"]["N"],
               "drift")
        rec = dict(delta=label,x=z["x"],kappa=z["kappa"],curvature=z["Rxx"],
                   detector=nominal(z,dg),exact=exact,detuned=varied,joint=joint)
        if label in BAND_ERRORS:
            temp_error = BAND_ERRORS[label]
            span = T+pm(temp_error)
            for data in (band,far):
                req = box(data["T"])
                demand(data["passed"] and req.lo<=span.lo<=span.hi<=req.hi,"band")
            local, = [q for q in band["cases"] if q["delta"]==label]
            outer, = [q for q in far["cases"] if q["delta"]==label]
            demand(local["cut"]==outer["cut"]==z["cut"][0]==z["cut"][1] and
                   outer["far"]==z["kappa"] and outer["M"]==z["M"],"band match")
            rec["band"] = check(z,dg,step,temp_error,box(local["Rt"]))
            print("wider band",label,rec["band"]["witness"]["N"],flush=True)
        cases.append(rec)
        print(label,*(v["witness"]["N"] for v in (exact,varied,joint)),flush=True)
    return dict(**provenance((*CODE,"deep_bins","deep_bins_slice"),files),
                passed=True,scope="T=.125 anchors. Joint uses entropy, band uses Rt. No peak claim.",
                T=fmt(T.lo),panels=PANELS,cases=cases,
                windows=pair(dict(radius=W,inner=INNER,outer=OUTER,buffer=BUFFER,
                                  relative_scale_error=SCALE)))


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
