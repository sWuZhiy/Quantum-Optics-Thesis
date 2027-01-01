"""Conditional two-setting readout bounds at two fixed longitudinal fields.

This uses the infinite-chain coexistence curve. Only the nominal g coordinates
are taken from the finite-cavity run, without using any of its distributions.
"""
import argparse
import json
from pathlib import Path

from ft_tc_enclosure import I, S, ZERO
from ft_tc_global_report import ROOT, sha, write
from ft_tc_low_peaks import MODULES, pair
from ft_tc_low_surface import Chart, box, mid, point, power, root
from ft_tc_open_trace import demand
from ft_tc_scale_field import pm, provenance
from ft_tc_scale_series import intersect
from ft_tc_upper_join import verified

POSITION, G_ERR, T_ERR, P_ERR = map(point, ("2e-7","1e-8","1e-6",".02"))
STEP, T_MAX = point(".0006"), point(".0001")
WIDER = {"0.4001":point(".002"),"0.4002":point(".0008")}


def slope(p):
    return -8*power(p["g"],3)*p["Mt"]


def derivatives(chart,span):
    """Boundary derivatives, including implicit variation of the optimizer x."""
    section = chart.at(span)
    demand(section.a[1][0].hi<0,"stencil outside first-order interval")
    p = chart.arc(span)
    x,g,u,a = p["x"],p["g"],slope(p),p["Mt"]
    v = section.val
    dx = -p["Rxt"]/p["Rxx"]
    b = v(x,0,2)+p["Rxt"]*dx
    c = v(x,0,3)+3*v(x,1,2)*dx+3*v(x,2,1)*dx*dx+v(x,3)*power(dx,3)
    gg = -8*(3*g*g*u*a+power(g,3)*b)
    ggg = -8*(6*g*u*u*a+3*g*g*gg*a+6*g*g*u*b+power(g,3)*c)
    demand(u.hi<0 and x.lo>0,"orientation")
    return dict(gt_span=u,gtt=gg,gttt=ggg,Mtt=b,Mttt=c)


def station(chart,peak,nominal,step=STEP):
    g = nominal+pm(POSITION)
    demand(g.lo<=box(peak["g"]).lo<=box(peak["g"]).hi<=g.hi,"peak setting")
    start = box(peak["T"])+pm(point(".0002"))
    f = lambda t:chart.arc(t)["g"]-g
    demand(chart.at(start).a[1][0].hi<0 and f(I(start.lo)).lo>0>f(I(start.hi)).hi,
           "coexistence bracket")
    t = root(start,f,lambda s:slope(chart.arc(s)))
    p = chart.arc(t)
    center = chart.arc(mid(t))
    for k in ("P","Q"):
        p[k] = intersect(p[k],center[k]+p[k+"t"]*(t-mid(t)))
    u = slope(p)
    demand(u.hi<0 and p["P"].lo>0 and p["Q"].lo>0,"observable sign")
    demand(not (p["Q"]+2*t*p["P"]*u/g).sign(),"Clapeyron identity")
    span = t+pm(step+2*T_MAX)
    d = derivatives(chart,span)
    trunc = I(d["gttt"].mag())*step*step/6
    return dict(T=t,g=g,nominal_g=nominal,P=p["P"],Q=p["Q"],gt=u,span=span,
                half_step=step,truncation=trunc,**d)


def readout(s,ep=P_ERR,eg=G_ERR,et=T_ERR):
    """Endpoint shifts are relative to the reported (possibly offset) center."""
    t,g,u = s["T"],s["g"],s["gt"]
    step = s["half_step"]
    demand(0<=et.lo<=et.hi<=T_MAX.hi and 0<=eg.lo<=eg.hi<g.lo and
           0<=ep.lo<=ep.hi<S and T_MAX.hi<step.lo,"readout range")
    central_shift = et*I(s["gtt"].mag())
    endpoint = (eg+et*I(s["gt_span"].mag()))/step
    rel = (central_shift+endpoint+s["truncation"])/(-u)
    demand(rel.hi<S,"uncertain slope sign")
    a = 1+pm(ep)
    factor = a*(1+pm(et)/t)*(1+pm(rel))/(1+pm(eg)/g)
    return dict(center_shift_error=central_shift,endpoint_error=endpoint,
                slope_relative_error=rel,measured_P=s["P"]*a,
                indirect_Q_factor=factor,indirect_Q=s["Q"]*factor)


def gaps(p,q):
    return dict(P_margin=p["measured_P"]-q["measured_P"],
                Q_margin=q["indirect_Q"]-p["indirect_Q"])


def threshold(larger,smaller):
    """Symmetric independent relative errors preserve the ordering below this."""
    a,b = I(larger.lo),I(smaller.hi)
    demand(a.lo>b.hi>0,"ranking overlap")
    return (a-b)/(a+b)


def limits(stations):
    # One-at-a-time thresholds for THIS sufficient interval test, not physical limits.
    p,q = [readout(z,ep=ZERO) for z in stations]
    direct = threshold(p["measured_P"],q["measured_P"])
    indirect = threshold(q["indirect_Q"],p["indirect_Q"])
    def search(key,hi):
        def ok(v):
            return gaps(*(readout(s,**{key:I(v)}) for s in stations))["Q_margin"].lo>0
        l,h = 0,hi.hi
        demand(ok(l) and not ok(h),"unbracketed readout limit")
        for _ in range(48):
            m = (l+h)//2
            if ok(m):
                l = m
            else:
                h = m
        return I(l,h)
    return dict(P_direct=direct,P_indirect=indirect,G_read=search("eg",point("8e-7")),
                T_read=search("et",T_MAX))


def protocol(chart,case,settings,step=STEP):
    stations = [station(chart,case[k],point(settings[k][0]),step) for k in ("P","Q")]
    p,q = stations
    demand(p["g"].lo>q["g"].hi and p["span"].hi<q["span"].lo,"distinct stations")
    a,b = [readout(z) for z in stations]
    margins = gaps(a,b)
    demand(min(z.lo for z in margins.values())>0,"observable rankings overlap")
    relaxed = gaps(*(readout(z,eg=POSITION) for z in stations))
    return dict(delta=chart.label,half_step=step.pair(),P_station=pair({**p,**a}),
                Q_station=pair({**q,**b}),margins=pair(margins),limits=pair(limits(stations)),
                equal_g_budget_margins=pair(relaxed))


def run(folder):
    files = [folder/k for k in ("chart.json","peaks.json","photon.json")]
    data,peaks = map(verified,files[:2])
    source = "code/src/ft_tc_low_photon.py"
    photon = json.loads(files[-1].read_bytes(),parse_float=str)
    demand(peaks["passed"] and photon["passed"] and photon["hashes"][source]==sha(ROOT/source)
           and (photon["J"],photon["omega"])==("-0.2",1),"input")
    demand([z["delta"] for z in peaks["cases"]]==["0.4001","0.4002"],"fields")
    cases = []
    for z in peaks["cases"]:
        chart = Chart(data,z["delta"],point(z["cut"]))
        settings = photon["nominal_g_T_phi"][chart.label]
        row = protocol(chart,z,settings)
        wide = protocol(chart,z,settings,WIDER[chart.label])
        for key in ("G_read","T_read"):
            demand(box(wide["limits"][key]).lo>box(row["limits"][key]).hi,"no gain")
        if chart.label=="0.4001":
            demand(box(wide["equal_g_budget_margins"]["Q_margin"]).lo>0,
                   "equal g budgets not certified")
        cases.append(dict(**row,wider=wide))
    params = dict(setting_g=POSITION,read_g=G_ERR,read_T=T_ERR,relative_P=P_ERR,
                  default_half_step=STEP,max_T_for_bounds=T_MAX)
    return dict(**provenance((*MODULES,"low_photon","low_signal"),files),passed=True,
                scope="Exact Delta. Thermodynamic coexistence and jump readout assumed.",
                assumptions=pair(params),cases=cases)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    opt = parser.parse_args()
    if opt.output.exists():
        raise FileExistsError(opt.output)
    result = run(opt.input.resolve())
    for z in result["cases"]:
        print(z["delta"],{key:value[0] for key,value in z["limits"].items()})
    write(opt.output,result)
