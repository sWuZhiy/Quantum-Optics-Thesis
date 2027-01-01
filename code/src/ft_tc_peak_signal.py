"""Static barrier, tolerances and a two-setting measurement design.

All limits refer to the equilibrium infinite-chain onset. Size and SI examples
are conditional diagnostics, not an experimental sensitivity certification.
"""
import argparse
from pathlib import Path

from ft_tc_enclosure import I
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_peak_audit import pair, MODULES
from ft_tc_peak_band import Surface, arc, box, point, root, power
from ft_tc_peak_chart import OLD
from ft_tc_scale_field import provenance
from ft_tc_scale_series import mid, intersect
from ft_tc_upper_join import verified

# Assumed energy h_Planck*nu and exact SI constants. No physical mapping is inferred.
NU = 8400000000
UNIT_ZJ = point("6.62607015e-13")*NU
UNIT_K = UNIT_ZJ/point(".01380649")
D0 = point(".40024")


def barrier(surface, p):
    t,x = p["T"],p["x"]
    sec = surface.section(t,D0)
    curvature = -sec.partial(I(0,x.hi),2)
    demand(curvature.lo>0,"path")
    # The factor x*(xc-x)^2 is maximized at xc/3.
    height = 2*curvature*power(x,3)/27
    n = t/height
    dx = -(p["Rt"]+x*p["Rxt"])/(x*p["Rxx"])
    demand(dx.lo>0,"upper branch")
    # Exactly local sensitivities at the ordered minimum; no finite-step promise.
    one_percent = x/(100*dx)
    # Only a formal two-weight scale, neglecting fluctuation prefactors.
    return dict(height=height,N_thermal=n,rel_P_T=dx/x,
                linear_one_percent_T=one_percent,linear_one_percent_K=one_percent*UNIT_K,
                one_log_weight_T_times_N=t*t/p["Q"])


def secant(surface,t,d):
    # Use a symmetric stencil along the boundary, same d at all three settings.
    step = point(".0002")
    span = t+I(-step.hi,step.hi)
    demand(surface.section(span,d).jets[1][0,0].hi<0,"secant crosses edge")
    p = arc(surface,span,d)
    g,u,a,b,c = [p[k] for k in ("g","gt","Rt","Mtt","Mttt")]
    v = -8*(3*g*g*u*a+power(g,3)*b)
    w = -8*(6*g*u*u*a+3*g*g*v*a+6*g*g*u*b+power(g,3)*c)
    trunc = I(w.mag())*step*step/6
    # Each endpoint has independent bounded temperature and coupling error.
    # T error consumes part of the half-step; bound |g'| also on that padding.
    temp_err = point("1e-7")
    wide = span+I(-temp_err.hi,temp_err.hi)
    demand(surface.section(wide,d).jets[1][0,0].hi<0, "endpoint")
    u_max = I(arc(surface,wide,d)["gt"].mag())
    g_err = point("1e-9")
    err = (g_err+temp_err*u_max)/step+trunc
    demand(u.hi<0,"orientation")
    return dict(slope=u,half_step=step,endpoint_g_err=g_err,endpoint_T_err=temp_err,
                truncation=trunc,slope_relative_error=err/(-u))


def station(surface,d,g):
    """For all actual calibrations in d and g, locate the true coexistence."""
    span = box([".125",".127"])
    demand(surface.section(span,d).jets[1][0,0].hi<0,"first-order interval")
    f = lambda t:arc(surface,t,d)["g"]-g
    demand(f(I(span.lo)).lo>0 and f(I(span.hi)).hi<0,"bracket")
    t = root(span,f,lambda s:arc(surface,s,d)["gt"])
    p = arc(surface,t,d)
    center = arc(surface,mid(t),d)
    # Bound each smooth peak over the setting box at fixed longitudinal field.
    for name in ("P","Q"):
        p[name] = intersect(p[name],center[name]+p[name+"t"]*(t-mid(t)))
    info = secant(surface,t,d)
    # Additional errors on P and central T,g in the indirect estimator.
    err_p = point(".002")
    err_t = point("1e-7")
    err_g = point("1e-9")
    a = 1+I(-err_p.hi,err_p.hi)
    b = 1+I(-err_t.hi,err_t.hi)/t
    c = 1+I(-err_g.hi,err_g.hi)/g
    e = info["slope_relative_error"].hi
    factor = a*b*(1+I(-e,e))/c
    return dict(T=t,g=g,P=p["P"],Q=p["Q"],**info,central_P_relative_error=err_p,
                indirect_Q_factor=factor,measured_P=p["P"]*a,indirect_Q=p["Q"]*factor)


def protocol(surface):
    d = box([".40024",".40024005"])
    tol = point("5e-8")
    loc = [station(surface,d,point(v)+I(-tol.hi,tol.hi))
           for v in (".547741915",".547739752")]
    p,q = loc
    demand(p["measured_P"].lo>q["measured_P"].hi and
           q["indirect_Q"].lo>p["indirect_Q"].hi,"signals overlap")
    return dict(delta=d.pair(),setting_g_err=tol.pair(),P_station=pair(p),Q_station=pair(q))


def run(folder):
    files = [folder/"chart.json",folder/"audit.json",OLD/"peaks.json"]
    surface = Surface(files[0])
    audit,old = map(verified,files[1:])
    demand(audit["passed"] and old["passed"],"inputs")
    data = audit["peaks"]["primary"]
    p,q = [{k:box(y) for k,y in data[name].items()} for name in ("P","Q")]
    dg,dt = p["g"]-q["g"],q["T"]-p["T"]
    gap = box(old["peaks"]["phi"]["g"])-box(old["peaks"]["Q"]["g"])
    widths = (gap.hi-gap.lo)//(dg.hi-dg.lo)
    dp,dq = p["P"]-q["P"],q["Q"]-p["Q"]
    demand(min(w.lo for w in (dg,dt,dp,dq))>0,"two signals")
    frequency = dg*NU
    # Sufficient arithmetic condition for ranking two independently noisy values.
    metrics = dict(dg=dg,dT=dt,dg_ppm=dg*1000000/p["g"],dg_Hz=frequency,dT_K=dt*UNIT_K,
                   P_contrast=dp/p["P"],Q_contrast=dq/q["Q"],
                   rank_err_P=dp/(p["P"]+q["P"]),rank_err_Q=dq/(q["Q"]+p["Q"]),
                   phi_peak=p["P"].sqrt(),delta_Q_zJ_per_site=dq*UNIT_ZJ,
                   Q_zJ_per_site=q["Q"]*UNIT_ZJ,N_083_zJ_full=point(".83")/(q["Q"]*UNIT_ZJ),
                   N_083_zJ_contrast=point(".83")/(dq*UNIT_ZJ),kelvin=UNIT_K)
    spans = audit["peaks"]["calibration"]
    lower = box(spans["P"]["g"])-box(spans["Q"]["g"])
    upper = box(spans["Q"]["T"])-box(spans["P"]["T"])
    demand(lower.lo>0 and upper.lo>0,"drift")
    return dict(**provenance((*MODULES,"peak_signal"),files),passed=True,
                nu_Hz=NU,primary=pair(metrics),width_gain=widths,
                barrier_P=pair(barrier(surface,p)),barrier_Q=pair(barrier(surface,q)),
                calibration=pair(dict(delta=box(spans["delta"]),dg=lower,dT=upper)),
                protocol=protocol(surface))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.input.resolve())
    print("old/new coupling-gap width >=",result["width_gain"])
    write(args.output,result)
