"""Certified change of sign at the maximum of the signed latent heat."""
import argparse
from fractions import Fraction as F
from pathlib import Path

from ft_tc_crossing_strip_shift import (CODE, Family, Strip, DeltaSlope, bracket, station,
    root, power, I, ONE, point, box, intersect, contiguous, pair, demand,
    write, provenance, verified)
from ft_tc_excess_zero import (ROOT, SOURCES, Jet, coefficients, pt, span, evaluate,
    majorant, ground_above)

SOURCE = ROOT/"results/runs/2027-01-02-ft-tc-crossing/strip"
MODULES = tuple(dict.fromkeys((*CODE, *SOURCES, "excess_zero", "return_mechanism")))
LEFT, RIGHT = F(".398"), F(".4")
EDGE = F(".012")
CROSS = box([".3992003867", ".3992003880"])


def far():
    """An affine support for R(0,d,0), independent of x, on each subinterval."""
    rows = []
    for k in range(4):
        l, r = LEFT+F(k,2000), LEFT+F(k+1,2000)
        center = (l+r)/2
        a = center+F(".8")
        faces = []
        for d in (l,r):
            m = 1/(4*a)-(d-center)/(4*a*a)
            demand(m>0 and 24*m*m>1, "large-x slope")
            blocks = ground_above(d, EDGE, F("1.5"), F(0), -4*m)
            faces.append(dict(delta=str(d), m=str(m), blocks=blocks))
        rows.append(dict(delta=span(l,r).pair(), faces=faces))
    contiguous(rows, "delta", pt(LEFT).lo, pt(RIGHT).hi)
    return rows


def field_series(a, b):
    d, center = span(a, b), pt((a+b)/2)
    base = coefficients(Jet(center, ONE))
    entire = coefficients(Jet(d, ONE))
    return center, base, entire


def zero_values(series, d, edge=EDGE):
    center, base, entire = series
    v = d-center
    dc = [z.d+v*u.dd for z,u in zip(base,entire)]
    c = [z.v+v*u.d for z,u in zip(base,entire)]
    # Remove dependency loss at d=.4, where x=0 solves R_x=0.
    c[1] = intersect(c[1], (pt(".4")-d)/(16*power(d+pt(".8"),3)*(d+pt(".4"))))
    whole = span(0, edge)
    curvature = evaluate(c, whole, 2)
    demand(curvature.hi<0 and c[1].lo>=0 and evaluate(c, pt(edge), 1).hi<0, "zero root")
    x = root(intersect(whole,-c[1]/curvature),lambda y:evaluate(c,y,1),lambda y:evaluate(c,y,2))
    m,md = evaluate(c,x),evaluate(dc,x,0,True)
    xd = -evaluate(dc,x,1,True)/evaluate(c,x,2)
    p0d = xd*m+x*md
    demand(p0d.hi<0, "P0 slope")
    return dict(x=x, M=m, P0=x*m, dx=xd, dP0=p0d, Rxx=curvature)


def drift(row,zero):
    """Bounds on K=Pmax-P0, W=Pmax-P(T_Q), H=K-W as functions of d."""
    derivatives = row["derivatives"]
    pm_d = box(derivatives["peak_P"])
    cp_d = box(derivatives["contrast_P"])
    if "values" in row:
        pm = box(row["values"]["peak_P"])
        cp = box(row["values"]["contrast_P"])
    else:
        pm = box(row["P"]["P"])
        cp = 1-box(row["Q"]["P"])/pm
    kd = pm_d-zero["dP0"]
    wd = pm_d*cp+pm*cp_d
    hd = kd-wd
    demand(kd.lo>0 and wd.hi<0 and cp.lo>0 and cp.hi<ONE.lo, "area slopes")
    out = dict(delta=box(row["delta"]), P0=zero["P0"], dP0=zero["dP0"],
               dK=kd, dW=wd, Rxx=zero["Rxx"], K=pm-zero["P0"])
    if "Q" in row:
        fixed = box(row["Q"]["P_d"])-zero["dP0"]
        motion = box(row["Q"]["Pt"])*box(derivatives["T_Q"])
        demand(motion.lo>fixed.hi and fixed.lo>0, "sign of direct and motion terms")
        hd = intersect(hd,fixed+motion)
        out.update(fixed=fixed,motion=motion,fraction=1/(1+fixed/motion))
    return dict(**out,dH=hd)


def envelope(rows,keys):
    return pair({key:I(min(row[key].lo for row in rows),max(row[key].hi for row in rows))
                 for key in keys})


def markers(c,peak,zero):
    """Partial derivatives at a peak. c is evaluated at fixed d."""
    t,x,m = (peak[k] for k in ("T","x","M"))
    f = c.at(t).val
    kappa = -x*x*peak["Rxx"]/m
    entropy = x*peak["Mt"]
    cv = t*x*f(x,0,2)
    sx = peak["Mt"]+x*peak["Rxt"]
    xt = -peak["Rxt"]/peak["Rxx"]
    fixed_g = x*sx/kappa
    line = (kappa-1)*entropy/kappa
    moving = t*sx*xt
    eta = x*sx/entropy
    demand(kappa.lo>0 and kappa.hi<ONE.lo and entropy.lo>0 and sx.lo>0, "response")
    intersect(fixed_g+line,peak["Pt"])
    intersect(entropy+cv+moving,peak["Qt"])
    x0,p0 = zero["x"],zero["P0"]
    frozen = x0*f(x0)
    gain = frozen-p0
    shift = peak["P"]-frozen
    demand(gain.lo>0, "thermal boost at fixed field")
    direct = peak["P_d"]-zero["dP0"]
    motion = peak["Pt"]*peak["dT"]
    return dict(T=t,g=peak["g"],x=x,M=m,P=peak["P"],Q=peak["Q"],Pt=peak["Pt"],
                Qt=peak["Qt"],kappa=kappa,eta=eta,ds=entropy,dc=cv,ds_dx=sx,
                dx_dt=xt,Pt_fixed_g=fixed_g,Pt_motion=line,Qt_motion=moving,
                gain=gain,shift=shift,H=peak["P"]-p0,
                dT_dd=peak["dT"],fixed=direct,motion=motion,dH=direct+motion)


def crossing(family):
    sides = []
    for sign,end in ((-1,CROSS.lo),(1,CROSS.hi)):
        d = I(end)
        c,w = Strip(family,d),DeltaSlope(family,d)
        q = station(c,w,"Q",bracket(d,"Q"))
        # Direct coefficients avoid enclosure loss of the wide Taylor expansion.
        a = coefficients(d)
        x = root(span(0,EDGE),lambda y:evaluate(a,y,1),lambda y:evaluate(a,y,2))
        p0 = x*evaluate(a,x)
        h = q["P"]-p0
        demand(h.sign()==sign, "crossing witness")
        sides.append(pair(dict(delta=d,T=q["T"],P=q["P"],P0=p0,H=h)))
    zero = zero_values(field_series(*map(F,CROSS.pair())),CROSS)
    c,w = Strip(family,CROSS),DeltaSlope(family,CROSS)
    p,q = [markers(c,station(c,w,k,bracket(CROSS,k)),zero) for k in ("P","Q")]
    demand(p["T"].hi<q["T"].lo and p["H"].lo>0 and not q["H"].sign(), "positions")
    demand(p["shift"].lo>0>q["shift"].hi and q["Pt"].hi<0 and p["Qt"].lo>0,
           "responses of peak locations")
    fraction = 1/(1+q["fixed"]/q["motion"])
    delta_t = -q["dH"]/q["Pt"]
    demand(fraction.lo>point(".9").hi and delta_t.lo>0, "slope")
    return dict(delta=CROSS.pair(), witnesses=sides,zero=pair(zero),P=pair(p),Q=pair(q),
                motion_fraction=fraction.pair(), return_minus_Q_slope=delta_t.pair())


def run():
    family = Family(SOURCE)
    summary = SOURCE/"summary.json"
    tables = [SOURCE/(name+"shift.json") for name in ("low-","","edge-")]
    files = [summary,*tables,*family.files]
    src = provenance(MODULES,files)
    prior = verified(summary)
    demand(prior["passed"] and prior["delta"]==["0.398","0.40026"] and
           prior["T"]==["0","infinity"], "prior peak coverage")
    strips = []
    for table in tables:
        data = verified(table)
        demand(data["passed"], "peak derivatives")
        strips.extend(data["cells"])
    contiguous(strips,"delta",pt(LEFT).lo,pt(RIGHT).hi)
    outer = far()
    series = field_series(LEFT,RIGHT)
    rows = [drift(row,zero_values(series,box(row["delta"]))) for row in strips]
    demand(rows[0]["K"].lo>0, "initial thermal peak")
    total = envelope(rows,["dP0","dK","dW","dH","Rxx"])
    high = [r for r in rows if "fixed" in r]
    contiguous([pair(r) for r in high],"delta",point(".3985").lo,pt(RIGHT).hi)
    parts = envelope(high,["fixed","motion","fraction"])
    location = crossing(family)
    demand(src["hashes"]==provenance(MODULES,files)["hashes"], "source drift")
    return dict(**src, passed=True, delta=span(LEFT,RIGHT).pair(),
                edge=str(EDGE), far=outer, zero_majorant=majorant()[1],
                bounds=total, components_from_3985=parts,
                crossing=location,cells=[pair(r) for r in rows],
                scope="Infinite-chain coexistence peaks and zero-temperature onset. "
                      "Comparisons refer to P(T_Q)-P(0), not to the joint temperature.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    path = parser.parse_args().output
    demand(not path.exists(),"output exists")
    write(path,run())
