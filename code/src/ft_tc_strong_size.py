"""Sharper sufficient sizes with the same equilibrium shots and median rule."""
import argparse
from fractions import Fraction
from math import comb, isfinite
from pathlib import Path

from ft_tc_deep_center import Design, requests, GAIN as CENTER_GAIN
from ft_tc_deep_sides import measured, HITS, GAIN, SOURCES as PRIOR
from ft_tc_enclosure import I, S, ONE, ZERO, fmt
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, pm, power, provenance
from ft_tc_scale_series import mid
from ft_tc_strong_size_kernel import parameters, certify_tail, hi, lo
from ft_tc_upper_join import verified

MODULES = (*PRIOR, "deep_center", "strong_size_kernel", "strong_size")
KEYS = (".05", ".02")
CENTER_LIMIT = point("3.5e-10")
SIDE_LIMIT = point(".24")


def estimate(design,n,measure):
    """Execute only the public design. The callback supplies actual readings."""
    plan = Design(**design["plan"])
    if type(n) is not int or n<plan.N:
        raise ValueError("system size below design threshold")
    t = Fraction(design["temperature"])
    left,right = requests(lambda g: measure("center",t,g),plan,design["offset"])
    p = measured(*[[measure("side",t,g) for _ in range(HITS)] for g in (left,right)])
    if not isfinite(p) or p<=0:
        raise ArithmeticError("jump unresolved")
    return dict(P=p,g=(left+right)/2,g_pair=(left,right))


def round_up(y):
    """Two significant decimal digits, upwards, for the new control settings."""
    demand(y.lo>0, "positive margin")
    grid = 10**max(len(str(y.hi))-2,0)
    return I(-(-y.hi//grid)*grid)


def sides(v,n,tol,gain,glo,ghi,cold,hot,outer):
    """Three events suffice: a large cold shot and either hot-side tail."""
    g = v["g"]
    if min(cold.lo,hot.lo,outer.lo,glo.lo)<=0:
        return None
    e0 = tol/20
    lower = e0.sqrt()*glo/(g*(1+gain))
    middle = (1-tol+e0).sqrt()*ghi/(g*(1-gain))
    upper = (1+tol).sqrt()*ghi/(g*(1+gain))
    return dict(normal=certify_tail(v,n,cold,lower,glo,"normal"),
                left=certify_tail(v,n,hot,middle,ghi,"left"),
                right=certify_tail(v,n,outer,upper,ghi,"right"))


def passed(certs,maximum):
    return all(z is not None and point(z["miss"]).hi<=maximum.lo for z in certs.values())


def search(v,check):
    """Find a witness on an integer grid, without claiming minimality."""
    step = 10**max(0,len(str(S//v["rate"].lo))-1)
    left = (10**6-1)//step
    right = max(1,left+1)
    while not check(right*step):
        left,right = right,2*right
        if right*step>10**19:
            raise ArithmeticError("no passing sufficient size")
    while left+1<right:
        m = (left+right)//2
        if check(m*step):
            right = m
        else:
            left = m
    return dict(N=right*step,grid=step,**check(right*step))


def same_sides(row,key):
    """Re-evaluate the original, full-width rectangles for nonadaptive shots."""
    ref = row["targets"][key]
    z = ref["settings"]
    v = parameters(row["bounds"],box(z["T"]),box(z["T_half_width"]))
    g = v["g"]
    gl,gh = box(z["g_lo"]),box(z["g_hi"])
    def check(n):
        certs = sides(v,n,point(key),GAIN,gl,gh,lo(g-gl),lo(gh-g),hi(gh-g))
        if certs and passed(certs,SIDE_LIMIT):
            return dict(tails=certs)
    rec = search(v,check)
    return dict(**rec,previous=ref["N"])


def adaptive(bounds,reference,key,retune,gain=GAIN):
    """Reuse the initial interval, number of bisections, and error budgets."""
    old = Design(**reference["plan"])
    nominal = point(reference["temperature"])
    dg = point(old.g_error)
    v = parameters(bounds,nominal,point(old.T_error))
    br = box([old.left,old.right])
    gr = br+pm(dg)
    q = point(old.threshold)
    residual = (hi(br)-lo(br))/2**(old.steps+1)
    demand(br.lo<v["g"].lo<=v["g"].hi<br.hi and gr.lo>0 and
           0<old.steps<=40 and q.lo>0 and dg.lo>=0, "initial design")
    # The classification threshold is in absolute quadrature units.
    normal = q*gr/(v["g"]*v["p"].sqrt()*(1+CENTER_GAIN))
    ordered = q*gr/(v["g"]*v["p"].sqrt()*(1-CENTER_GAIN))

    def check(n):
        if retune:
            def allowance(k):
                return 8*power(hi(gr),3)*(v["thermal"]+k*v["t"]/(n*v["x"]))
            pad = round_up(dg+allowance(27))
            offset = round_up(pad+residual+dg+allowance(7))
        else:
            pad = point(old.pad)
            offset = point(reference["offset"])
        if 2*pad.hi>=br.hi-br.lo or pad.lo<=dg.hi:
            return None
        inner = lo(offset-(pad+residual+dg))
        outer = hi(offset+(pad+residual+dg))
        if inner.lo<=0 or outer.hi>=v["g"].lo:
            return None
        controls = I(inner.lo,outer.hi)
        tails = sides(v,n,point(key),gain,v["g"]-controls,v["g"]+controls,
                      inner,inner,outer)
        if not tails or not passed(tails,SIDE_LIMIT):
            return None
        center = dict(normal=certify_tail(v,n,pad-dg,normal,gr,"normal",True),
                      left=certify_tail(v,n,pad-dg,ordered,gr,"left",True))
        if not passed(center,CENTER_LIMIT):
            return None
        plan = old._replace(N=n,pad=fmt(pad.lo))
        return dict(design=dict(plan=plan._asdict(),temperature=fmt(nominal.lo),
                                offset=fmt(offset.lo),side_gain=fmt(gain.hi)),
                    radius=fmt((pad+residual).hi),T_drift=fmt(v["drift"].hi),
                    gt_ratio=fmt(v["G"].hi),center=center,tails=tails)

    return search(v,check)


def sampling(records):
    """Union over three one-sided median events and all localization shots."""
    demand(HITS==101 and SIDE_LIMIT.lo==24*S//100, "counts")
    tail = sum(comb(HITS,j)*24**j*76**(HITS-j)
               for j in range((HITS+1)//2,HITS+1))*ONE/100**HITS
    steps = sum(v["design"]["plan"]["steps"] for v in records if "design" in v)
    total = steps*CENTER_LIMIT+3*len(records)*tail
    demand(total.hi<point("1e-6").lo, "joint confidence")
    return dict(estimates=len(records),shots_per_side=HITS,localization=steps,
                total=steps+2*HITS*len(records),any_failure=fmt(total.hi),
                median_failure=fmt(tail.hi))


def peak_plan(row,plans):
    """One initial interval for all six stations, one threshold per field."""
    base = next(z for z in plans if z["delta"]==row["delta"] and z["tag"]=="fixed_T")
    old = Design(**base["plan"])
    t = mid(box(row["bounds"]["t"]))
    grid = S//10**10
    t = I(((t.lo+grid//2)//grid)*grid)
    q = {"0.3985":".015","0.3995":".010"}[row["delta"]]
    old = old._replace(left=".5472",right=".5477",threshold=q)
    return dict(plan=old._asdict(),temperature=fmt(t.lo))


def run(folder,peaks=None):
    paths = [folder/k for k in ("sides.json","center.json")]
    sides0,center0 = map(verified,paths)
    demand(sides0["passed"] and center0["passed"] and
           point(sides0["calibration"]).lo==GAIN.lo and
           point(center0["gain"]).lo==CENTER_GAIN.lo,"reference")
    base = sides0["cases"]
    extra = []
    if peaks:
        for path in peaks:
            data = verified(path)
            paths.append(path)
            demand(data["passed"], "peak input")
            for v in data["cases"]:
                for tag in ("P","Q","joint"):
                    extra.append(dict(delta=v["delta"],tag=tag,
                                      bounds=v["stations"][tag]["bounds"]))
    demand(len(base)==6 and len(extra)<=6,"design family")
    cases = []
    for j,row in enumerate(base+extra):
        targets = {}
        for key in KEYS:
            plans = center0["groups"][key]["rows"]
            results = {}
            if j<len(base):
                ref, = [z for z in plans if (z["tag"],z["delta"])==(row["tag"],row["delta"])]
                results["paired"] = same_sides(row,key)
                results["original"] = adaptive(row["bounds"],ref,key,False)
                results["original"]["previous"] = ref["plan"]["N"]
            else:
                ref = peak_plan(row,plans)
            results["retuned"] = adaptive(row["bounds"],ref,key,True)
            if j>=len(base) and key==".05":
                # Same gain and positioning budgets for both longitudinal fields.
                coarse = dict(ref,plan=dict(ref["plan"],g_error="1e-10",T_error="3e-8"))
                results["common"] = adaptive(row["bounds"],coarse,key,True,CENTER_GAIN)
                if row["delta"]=="0.3985":
                    relaxed = dict(ref,plan=dict(ref["plan"],g_error="5e-10",T_error="1e-7"))
                    results["relaxed"] = adaptive(row["bounds"],relaxed,key,True,CENTER_GAIN)
            targets[key] = results
            print(row["delta"],row["tag"],key,[(k,u["N"]) for k,u in results.items()])
        cases.append(dict(delta=row["delta"],tag=row["tag"],targets=targets))
    families = {k:sampling([z[k] for v in cases for z in v["targets"].values() if k in z])
                for k in ("paired","original","retuned","common","relaxed")
                if any(k in z for v in cases for z in v["targets"].values())}
    return dict(**provenance(MODULES,paths),passed=True,cases=cases,
                families=families,center_gain=fmt(CENTER_GAIN.hi),
                center_miss=fmt(CENTER_LIMIT.hi),side_miss=fmt(SIDE_LIMIT.hi),
                scope="Separate ensembles, no simulated shots. N>=listed witness per design.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--peaks",type=Path,nargs="+")
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.input.resolve(),[p.resolve() for p in args.peaks or []])
    print(result["families"])
    write(args.output,result)
