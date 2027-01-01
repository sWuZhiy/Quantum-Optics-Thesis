"""Full-band peak ordering, local magnetic environments and calibration drifts."""
import argparse
from pathlib import Path

from ft_tc_bridge_thermal import response
from ft_tc_enclosure import I, Jet, ONE, fmt, scaled
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_peak_band import D, X, T, Surface, arc, box, point, root
from ft_tc_peak_chart import OLD
from ft_tc_rectangle import contiguous
from ft_tc_scale_field import provenance, Field
from ft_tc_scale_series import inside
from ft_tc_sextic_box import sextic_box
from ft_tc_upper_join import verified

MODULES = ("peak_audit","peak_band","peak_chart","enclosure","scale_field","scale_series",
           "scale_window","scale_coeff","bridge_thermal","global_report","upper_join",
           "rectangle","sextic_box","upper_bounds","open_trace")


def pair(z):
    return {k:v.pair() for k,v in z.items()}


def hull(values):
    return I(min(z.lo for z in values),max(z.hi for z in values))


def environment(t,d):
    """Zero-field susceptibility resolved by the two spins flanking the flip."""
    beta = Jet(t,ONE).inv()
    j = point(".8")
    w = (-beta*((j+d)/2)).exp()
    v = (-beta*d).exp()
    b = 2*w/(1-v+((1-v)*(1-v)+4*w*w).sqrt())
    norm = (1+w*b)*(1+w*b)*(1+b*b)
    probs = ((1+w*w)/norm,2*b*w*(1+v)/norm,b*b*(w*w+v*v)/norm)
    gaps = (j+d,d,j-d)
    parts = []
    total = response(t,d)
    acc = Jet(I(0))
    for p,e in zip(probs,gaps,strict=True):
        u = (-beta*e).exp()
        k = (1-u)/(1+u)/(4*e)
        acc = acc+p*k
        parts.append(dict(gap=e,p=p.v,p_t=p.d,k=k.v,k_t=k.d,
            weight=p.d*k.v,local=p.v*k.d,weight2=p.dd*k.v,
            cross=2*p.d*k.d,local2=p.v*k.dd))
    demand(all(not z.sign() for a in (sum(probs)-1,acc-total) for z in (a.v,a.d,a.dd)),
           "conditional response")
    sums = {k:sum(p[k] for p in parts) for k in ("weight","local","weight2","cross","local2")}
    return parts,dict(**sums,alpha=acc.v,alpha_t=acc.d,alpha_tt=acc.dd)


def tiles(surf):
    rows = []
    def visit(a,b,depth):
        t = I(a,b)
        sec = surf.section(t,D)
        u = I(0,X.hi)
        f = sec.jets[1][0,0]
        z = dict(T=t,F=f,curvature=sec.partial(u,2),R_t=sec.partial(u,0,1),
                 R_x_end=sec.partial(X,1))
        ok = z["curvature"].hi<0 and z["R_t"].lo>0 and z["R_x_end"].hi<0
        if ok and f.lo<=0:
            obs = arc(surf,t,D)
            keys = ("St","St_direct","Pt","Qt","Ptt","Qtt","x")
            z.update({k:obs[k] for k in keys})
            ok = z["St"].lo>0 and z["St_direct"].lo>0
            for k in ("P","Q"):
                if not z[k+"t"].sign():
                    ok &= z[k+"tt"].hi<0
                    if z[k+"tt"].hi<0:
                        dz = -obs[k+"tz"]/obs[k+"tt"]
                        z[k+"_Tz"] = dz
                        z[k+"_Gz"] = obs["gz"]+obs["gt"]*dz
        if not ok:
            demand(depth<12,"tile")
            m = (a+b)//2
            visit(a,m,depth+1)
            visit(m,b,depth+1)
        else:
            rows.append(pair(z))
    knots = [T.lo+(T.hi-T.lo)*i//64 for i in range(65)]
    for a,b in zip(knots,knots[1:]):
        visit(a,b,0)
    contiguous(rows,"T",T.lo,T.hi)
    return rows


def locate(surf,d,k):
    # Independent sign brackets are used only on the wider sections.
    lo,hi = map(point,(".125",".127"))
    span = I(lo.lo,hi.hi)
    demand(surf.section(span,d).jets[1][0,0].hi<0,"not on arc")
    f = lambda t:arc(surf,t,d)[k+"t"]
    demand(f(lo).lo>0 and f(hi).hi<0,"orientation")
    t = root(span,f,lambda q:arc(surf,q,d)[k+"tt"])
    a = arc(surf,t,d)
    demand(not a[k+"t"].sign() and a[k+"tt"].hi<0, "peak")
    a["Tz"] = -a[k+"tz"]/a[k+"tt"]
    a["Gz"] = a["gz"]+a["gt"]*a["Tz"]
    return a


def check(surf,old):
    rows = []
    for t,d in ((".1196",".40024"),(".12345",".4002417"),(".126",".4002543"),
                (".127",".40024"),(".131",".40026")):
        s = surf.section(point(t),point(d))
        z = sextic_box(point(t),point(d))
        for j,k in enumerate(("a2","a4","a6")):
            demand(not (s.jets[j][0,0]-z[k]).sign(), "paths")
        if d==".40024":
            for j,a in enumerate(old.jets(point(t))):
                for i,val in enumerate((a.v,a.d,a.dd)):
                    demand(not (s.jets[j][i,0]-val).sign(),"prior trace")
        rows.append([t,d])
    return rows


def run(folder):
    files = [folder/"chart.json",OLD/"window.json",OLD/"peaks.json",OLD/"field.json"]
    surf = Surface(files[0])
    window,old,data = map(verified,files[1:])
    demand(window["passed"] and old["passed"] and window["delta"]==["0.40024","0.40026"],
           "coverage")
    comparisons = check(surf,Field(data))
    tiles_out = tiles(surf)
    drifts = {key:hull([box(r[key]) for r in tiles_out if key in r])
              for key in ("P_Tz","Q_Tz","P_Gz","Q_Gz")}
    # Both peak branches extend to the same point at the fold.
    drifts.update(delta_g_per_e=drifts["Q_Gz"]-drifts["P_Gz"],
                  delta_T_per_e=drifts["P_Tz"]-drifts["Q_Tz"])
    demand(drifts["delta_g_per_e"].lo>0 and drifts["delta_T_per_e"].lo>0,
           "ordering of the slopes")
    env = window["thresholds"]["touch"]
    t,d = box(env["T"]),box(env["delta"])
    parts,vals = environment(t,d)
    vals.update(explicit=1/t,magnetic=vals["alpha_tt"]/vals["alpha_t"],
                normalization=-vals["alpha_t"]/vals["alpha"])
    bands = []
    for i in range(64):
        a = T.lo+(T.hi-T.lo)*i//64
        b = T.lo+(T.hi-T.lo)*(i+1)//64
        _,v = environment(I(a,b),D)
        bands.append(v)
    ranges = {k:hull([r[k] for r in bands]) for k in bands[0]}
    demand(ranges["local"].hi<0<ranges["alpha_t"].lo and
           ranges["cross"].hi<0 and ranges["local2"].hi<0<ranges["alpha_tt"].lo,
           "thermal sign")
    cases = {}
    for label,span in (("primary",point(".40024")),("calibration",box([".40024",".400242"]))):
        results = {k:locate(surf,span,k) for k in ("P","Q")}
        if label=="primary":
            for k,name in zip(("P","Q"),("phi","Q")):
                for v in ("T","g"):
                    demand(inside(results[k][v],box(old["peaks"][name][v])),"nested peak")
        cases[label] = dict(delta=span.pair(),**{k:pair(v) for k,v in results.items()})
    return dict(**provenance(MODULES,files),passed=True,off_grid=comparisons,tiles=tiles_out,
                environments=[pair(z) for z in parts],touch=pair(vals),band=pair(ranges),
                peaks=cases,drifts=pair(drifts))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.input.resolve())
    print(len(result["tiles"]),result["peaks"]["primary"]["P"]["g"])
    write(args.output,result)
