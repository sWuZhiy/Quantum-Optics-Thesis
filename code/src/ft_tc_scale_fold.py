"""Coalescence: compare the g-width and the interior jump profile to fold scaling."""
import argparse
from pathlib import Path

from ft_tc_bridge_thermal import response,point,box
from ft_tc_enclosure import I,scaled,fmt,quartic_box
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import R,power,pm,provenance
from ft_tc_scale_series import mid,inside,root
from ft_tc_scale_window import confinement,read_prior,TS,D,G,local_g
from ft_tc_sextic_box import sextic_box
from ft_tc_upper_join import verified


def limit(fold):
    t,d,g=[box(fold[k]) for k in ("T","delta","g")]
    # At the true stationary root, the term 2 F_beta/T^3 vanishes.
    b=quartic_box(t,d,"beta")
    demand(b.v.sign()==b.d.sign()==0,"fold")
    k=quartic_box(t,d,"delta").d
    m=b.dd/(2*power(t,4))
    a=response(t,d).d
    v=sextic_box(t,d)["a6"]
    demand(min(k.lo,m.lo,v.lo,a.lo)>0, "degenerate fold")
    u=(k/m).sqrt()
    width_half=8*power(g,3)*a*u
    x=k/(2*v)
    return dict(d=d,g=g,t=t,F_delta=k,half_F_TT=m,alpha_T=a,v=v,
                T_half=u,g_half=width_half,phi_center=x.sqrt()/(4*g),
                Q_center=t*a*x,gap_center=k*k/(4*v*a),
                integrated_Q=4*width_half*t*a*x/3)


def threshold(t0,d,o,step):
    # One positive, one negative end. The old proof gives exactly two roots.
    ends=sorted((t0.lo,t0.lo+o*2*step.hi))
    span=I(*ends)
    f=lambda t:quartic_box(t,d,"beta")
    demand(inside(span,TS) and f(I(span.lo)).v.sign()==-o and
           f(I(span.hi)).v.sign()==o,"fold bracket")
    # Use bisection only. Near the merging zero the beta derivative gets small.
    for _ in range(95):
        m=mid(span)
        a=f(m).v.sign()
        demand(a,"unclear branch")
        span=I(span.lo,m.hi) if a==o else I(m.lo,span.hi)
    demand((-f(span).d*o).lo>0,"wrong orientation")
    return span


def high_order(x,j):
    """R-series Cauchy majorant after -F*x-v*x^2, before the log bound."""
    u=I(x.hi)
    b=R-u
    r=power(R,3)
    if j==0:
        return power(u,3)/(r*b)
    if j==1:
        return (3*u*u/b+power(u,3)/(b*b))/r
    return (6*u/b+6*u*u/(b*b)+2*power(u,3)/(b*b*b))/r


def coexist(t,d,cut):
    """Here T is prescribed. The equilibrium coupling is enclosed *after* maximizing."""
    p=sextic_box(t,d)
    a=-p["a2"]
    f,v=p["a4"],p["a6"]
    demand(f.hi<0<v.lo and (a-response(t,d).v).sign()==0,"wrong side")
    u=I(0,cut.hi)
    bound=t*point(".6")
    rx=lambda x:-f-2*v*x+pm(bound*high_order(x,1))
    rxx=lambda x:-2*v+pm(bound*high_order(x,2))
    demand(rxx(u).hi<0 and rx(cut).hi<0,"unresolved curvature")
    x=root(u,rx,rxx)
    demand(0<x.lo<=x.hi<cut.lo and not rx(x).sign(),"missing small maximum")
    y=mid(x)
    gain=-y*(f+y*v)+pm(bound*high_order(y,0))+rx(x)*(x-y)
    demand(gain.lo>0,"no gain")
    g=1/(4*(a+gain).sqrt())
    ft=-quartic_box(t,d,"beta").d/(t*t)
    # For R_T retain the linear term only.
    ratio=x/R
    rt=response(t,d).d-x*ft+pm((point(".6")+t.inv())*ratio*ratio/(R-x))
    demand(inside(g,G) and rt.lo>0,"heating")
    # alpha(Ts)-alpha(Tc)=gain. Check the integral on a short forward interval.
    span=I(t.lo,t.hi+scaled("1e-8"))
    slope=response(span,d).d
    demand(inside(span,TS) and slope.lo>0 and (gain/slope).hi<scaled("1e-8"),"spinodal")
    slope=response(I(t.lo,t.hi+(gain/slope).hi),d).d
    return dict(T=t,g=g,phi=x.sqrt()/(4*g),Q=t*x*rt,gap=gain/slope)


def section(rect,limits,eps):
    t0=mid(limits["t"])
    d=mid(limits["d"])-eps
    e=limits["d"]-d
    demand(inside(d,D) and e.lo>0, "fold side")
    step=limits["T_half"]*e.sqrt()
    t1,t2=[threshold(t0,d,o,step) for o in (-1,1)]
    gr,gl=local_g(t1,d),local_g(t2,d)
    W=limits["g_half"]*e.sqrt()
    cut=I((7*e).hi)
    margin=confinement(rect,TS.inv(),point(".046")*e,cut)
    points=[]
    for lab in ("-.5","0",".5"):
        s=point(lab)
        t=t0+mid(s*step)
        z=coexist(t,d,cut)
        demand(gl.hi<z["g"].lo<z["g"].hi<gr.lo,"g not inside")
        y=(limits["g"]-z["g"])/W
        shape=1-s*s
        normalized=dict(scaled_g=y,
              phi_ratio=z["phi"]/(limits["phi_center"]*(e*shape).sqrt()),
              Q_ratio=z["Q"]/(limits["Q_center"]*e*shape),
              gap_ratio=z["gap"]/(limits["gap_center"]*e*e*shape*shape))
        points.append(dict(s=lab,**{k:v.pair() for k,v in {**z,**normalized}.items()}))
    return dict(epsilon=e.pair(),delta=fmt(d.lo),cut=fmt(cut.hi),margin=margin,
                Tminus=t1.pair(),Tplus=t2.pair(),g_upper=gr.pair(),g_lower=gl.pair(),
                width=(gr-gl).pair(),width_ratio=((gr-gl)/(2*W)).pair(),points=points)


def run(folder):
    path=folder/"window.json"
    window=verified(path)
    rect,_=read_prior()
    demand(window["passed"] and scaled(window["topology"]["F_delta_max"])<scaled(".046")
           and scaled(window["monotonic"]["contour"]["log_bound"])==scaled(".512"),"new window")
    limits=limit(window["thresholds"]["touch"])
    sections=[section(rect,limits,point("1e-"+str(k))) for k in (8,10,12,14,16)]
    src=provenance(("scale_fold","scale_window","scale_series","scale_field",
                    "bridge_thermal","enclosure","sextic_box","upper_join","global_report",
                    "open_trace"),[path])
    return dict(**src,passed=True,limits={k:v.pair() for k,v in limits.items()},
                sections=sections)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",required=True,type=Path)
    cli.add_argument("--output",required=True,type=Path)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    doc=run(args.input.resolve())
    write(args.output,doc)
    print({k:float(v[0]) for k,v in doc["limits"].items()})
    for z in doc["sections"]:
        print(*[[float(y) for y in p] for p in (z["width_ratio"],z["points"][1]["Q_ratio"])])
