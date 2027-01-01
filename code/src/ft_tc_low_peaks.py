"""Certify unique interior peaks and compare signal strengths on two sections."""
import argparse
from pathlib import Path

from ft_tc_bridge_thermal import response
from ft_tc_enclosure import I, fmt
from ft_tc_global_report import write
from ft_tc_low_chart import CODE
from ft_tc_low_surface import Chart, bounds, point, box, power, root, mid
from ft_tc_open_trace import demand
from ft_tc_rectangle import contiguous
from ft_tc_scale_field import provenance
from ft_tc_scale_series import intersect
from ft_tc_sextic_box import sextic_box
from ft_tc_upper_join import verified

MODULES = (*CODE,"low_surface","low_peaks","scale_series","rectangle","upper_bounds",
           "bridge_thermal","upper_join","sextic_box","pair_trace")


def pair(rec):
    return {k:v.pair() for k,v in rec.items()}


def check(chart):
    comparisons = []
    for t in (".10",".10384",".12555",".131",".14"):
        c = chart.at(point(t))
        f = sextic_box(c.t,chart.d)
        a = response(c.t,chart.d)
        demand(all(not (y+c.a[0][i]).sign() for i,y in enumerate((a.v,a.d,a.dd))),"Kubo")
        demand(all(not (f[k]-c.a[i][0]).sign() for i,k in enumerate(("a2","a4","a6"))),
               "independent path check")
        comparisons.append(t)
    return comparisons


def cover(chart,window):
    low,high = box(window["T_minus"]),box(window["T_plus"])
    for edge in (low,high):
        demand(not chart.at(edge).a[1][0].sign(),"quartic mismatch")
    cells = []
    def visit(l,r,depth):
        t = I(l,r)
        s = chart.at(t)
        fields = I(0,chart.cut.hi)
        z = dict(T=t,Rxx=s.val(fields,2),Rt=s.val(fields,0,1),Rx_end=s.val(chart.cut,1))
        passed = z["Rxx"].hi<0 and z["Rt"].lo>0 and z["Rx_end"].hi<0
        if passed:
            q = chart.arc(t)
            for key in ("St","Pt","Qt","Ptt","Qtt"):
                z[key] = q[key]
            passed = q["St"].lo>0 and all(q[k+"t"].sign() or q[k+"tt"].hi<0 for k in ("P","Q"))
        if not passed:
            demand(depth<13,"coverage failure "+str(pair(z)))
            m = mid(t).lo
            visit(l,m,depth+1)
            visit(m,r,depth+1)
        else:
            cells.append(pair(z))
    knots = [low.lo+(high.hi-low.lo)*i//64 for i in range(65)]
    for l,r in zip(knots,knots[1:]):
        visit(l,r,0)
    contiguous(cells,"T",low.lo,high.hi)
    return cells


def peak(chart,k,rows):
    unresolved = [box(z["T"]) for z in rows if not box(z[k+"t"]).sign()]
    demand(unresolved,"stationary brackets")
    span = I(unresolved[0].lo,unresolved[-1].hi)
    slope = lambda t:chart.arc(t)[k+"t"]
    demand(chart.at(span).a[1][0].hi<0 and slope(I(span.lo)).lo>0>slope(I(span.hi)).hi,
           "bracket")
    t = root(span,slope,lambda t:chart.arc(t)[k+"tt"])
    z = chart.arc(t)
    demand(not z[k+"t"].sign() and z[k+"tt"].hi<0,"root")
    # Bound both observables by the mean value theorem, using the interval slope.
    h = chart.arc(mid(t))
    for name in ("P","Q","g"):
        grad = z[name+"t"] if name!="g" else -8*power(z["g"],3)*z["Mt"]
        z[name] = intersect(z[name],h[name]+grad*(t-mid(t)))
    s = chart.at(t)
    x = z["x"]
    z["curvature"] = -s.val(I(0,chart.cut.hi),2)
    edge = (x*121/100).hi
    demand(edge<chart.cut.lo,"detector window")
    z["curvature_bin"] = -s.val(I(0,edge),2)
    z["height"] = -2*s.val(I(0,x.hi),2)*power(x,3)/27
    z["N_thermal"] = t/z["height"]
    z["phi"] = z["P"].sqrt()
    z["one_percent_T"] = -x*x*z["Rxx"]/(100*(z["Mt"]+x*z["Rxt"]))
    demand(min(z[key].lo for key in ("Q","P","x","height","curvature","one_percent_T"))>0,
           "nonpositive peak")
    return z


def case(data,w):
    c = Chart(data,w["delta"],point(w["cut"]))
    probes = check(c)
    rows = cover(c,w)
    p,q = (peak(c,k,rows) for k in ("P","Q"))
    dg,dt = p["g"]-q["g"],q["T"]-p["T"]
    contrast_p,contrast_q = 1-q["P"]/p["P"],1-p["Q"]/q["Q"]
    demand(min(dg.lo,dt.lo,contrast_p.lo,contrast_q.lo)>0,"overlap")
    return dict(delta=c.label,cut=w["cut"],P=pair(p),Q=pair(q),
                metrics=pair(dict(dg=dg,dT=dt,P_contrast=contrast_p,Q_contrast=contrast_q,
                     g_ppm=1000000*dg/p["g"],abs_dQ=q["Q"]-p["Q"],abs_dP=p["P"]-q["P"],
                     width=box(w["g_upper"])-box(w["g_lower"]))),
                checks=probes,cells=rows)


def run(folder):
    files = [folder/"chart.json",folder/"window.json"]
    data,win = map(verified,files)
    demand(win["passed"] and [w["delta"] for w in win["sections"]]==["0.4001","0.4002"],
           "window")
    cases = [case(data,w) for w in win["sections"]]
    ell,disks,errors = bounds()
    for k in ("dg","dT","P_contrast","Q_contrast","abs_dP","abs_dQ"):
        demand(box(cases[0]["metrics"][k]).lo>box(cases[1]["metrics"][k]).hi,"comparison")
    return dict(**provenance(MODULES,files),passed=True,cases=cases,
                ellipse=ell,disks=disks,budgets=[[fmt(e.hi) for e in line] for line in errors])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    opt = parser.parse_args()
    if opt.output.exists():
        raise FileExistsError(opt.output)
    result = run(opt.input.resolve())
    for z in result["cases"]:
        print(z["delta"],len(z["cells"]),z["metrics"]["dg"])
    write(opt.output,result)
