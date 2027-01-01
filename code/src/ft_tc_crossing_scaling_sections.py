"""Certified same-coupling temperature crossings, compared to asymptotic laws.

All roots use the full enclosed infinite-chain response first.  Formulae for
the limits are evaluated separately and never determine the numerical roots.
"""
import argparse
from pathlib import Path

from ft_tc_crossing_scaling import (
    pt,pm,packed,span,mid,overlap,root,power,width,FOLD,CHART,FOLDER)
from ft_tc_crossing_scaling_region import (
    CODES,REGION,verify_region,INNER,side_curvature)
from ft_tc_enclosure import I, ONE, S, ZERO, fmt, scaled
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified,box

SCRIPTS = (*CODES,"crossing_scaling_sections")
SECTIONS = FOLDER/"sections.json"


def coupling(m):
    return 1/(4*m.sqrt())


def cost(g):
    return 1/(16*g*g)


def entry(data,t,d,*,touch=False):
    v=data.at(t,d)
    if touch:
        demand(not v.s.F.sign() and not v.x.lo,"tricritical contact")
        kind="TC"
    else:
        demand(v.s.F.sign(),"order unresolved")
        kind="I" if v.s.F.hi<0 else "II"
    return dict(kind=kind,**packed(T=t,M=v.value,g=v.g,x=v.x,P=v.P,Q=v.Q,
                                    F=v.s.F,M_T=v.mt))


def turning_pair(data,d):
    if d.pair()==data.d.pair():
        return data.t,data.t
    return data.change(d),data.turn(d)


def find_root(data,d,tm,c,side):
    """Solve M=c on one monotone half. Use only the certified concavity range."""
    peak=data.at(tm,d)
    gain=peak.value-c
    demand(gain.lo>0 and side in (-1,1),"root below turn")
    # Uniform curvatures are re-evaluated on this full temperature interval.
    curvature=-data.at(data.tb,d).partial()
    demand(curvature.lo>0,"curvature")
    margin=(2*gain/curvature).sqrt()
    interval=tm+side*I(margin.lo*9//10,-(-margin.hi*11//10))
    cell=overlap(interval,data.tb)
    def grad(t):
        return span(data.at(I(t.lo),d).mt,data.at(I(t.hi),d).mt)
    def residual(t):
        return data.at(t,d).value-c
    return root(cell,residual,grad,-side)


def reference(data,l,gamma):
    star=data.constants
    b,B,C,ap,a=(star[k] for k in ("b","B_first","B_cont","A_D","alpha"))
    g=coupling(a)
    w=ap*l
    def solution(side,slope):
        disc=w*w+4*slope*a*gamma/g
        demand(disc.lo>0,"limiting discriminant")
        return (w+side*disc.sqrt())/slope
    if gamma.lo>0:
        left,right=solution(-1,B),solution(1,C)
    else:
        demand(l!=0,"touch")
        both=B if l<0 else C
        left,right=solution(-1,both),solution(1,both)
    def amplitude(y):
        if y.hi>=0:
            demand(y.lo>=0 or not gamma.mag() and not y.sign(),"limit side")
            return ZERO,ZERO
        return -a*b*y,-data.t*b*y*(w-B*y)
    p,q=amplitude(left)
    pp,qq=amplitude(right)
    return dict(left=left,right=right,W=right-left,P_in=p,Q_in=q,P_out=pp,Q_out=qq)


def pair(data,d,z,l,gamma,temps):
    """Delta=d*+l z, fixed g=g_tc(Delta)+gamma z^2, temperatures solved ab initio."""
    tc,tm=temps
    m0=data.station(tc,d).alpha
    gtc=coupling(m0)
    g=gtc+gamma*z*z
    c=cost(g)
    contact=not gamma.mag()
    is_tc=(contact and l>0,contact and l<0)
    temp=[tc if is_tc[i] else find_root(data,d,tm,c,sign) for i,sign in enumerate((-1,1))]
    a,b=[entry(data,t,d,touch=is_tc[i]) for i,t in enumerate(temp)]
    demand(temp[0].hi<temp[1].lo and box(a["M_T"]).lo>0 and box(b["M_T"]).hi<0
           and not (box(a["M"])-c).sign() and not (box(b["M"])-c).sign(),
           "two monotone crossings of the same cost")
    observed=dict(left=(temp[0]-tc)/z,right=(temp[1]-tc)/z,W=(temp[1]-temp[0])/z,
                  P_in=box(a["P"])/z,Q_in=box(a["Q"])/(z*z),
                  P_out=box(b["P"])/z,Q_out=box(b["Q"])/(z*z))
    pred=reference(data,l,gamma)
    errors={key:observed[key]-val for key,val in pred.items()}
    return dict(l=l,z=fmt(z.lo),gamma=fmt(gamma.lo),**packed(delta=d,Tc=tc,Tm=tm,
                g=g,g_tc=gtc),order=[a["kind"],b["kind"]],start=a,end=b,
                observed=packed(**observed),limit=packed(**pred),error=packed(**errors))


def side(data,d,z,l,temps):
    tc,tm=temps
    m0=data.station(tc,d).alpha
    top=data.at(tm,d)
    f=top.s.F
    demand((d-data.d).sign()==l==f.sign()==(tm-tc).sign() and
           not top.mt.sign(),"turn location")
    delta=d-data.d
    depth=(coupling(m0)-top.g)/(delta*delta)
    shift=(tm-tc)/delta
    k="first" if l<0 else "cont"
    b=data.constants["B_"+k]
    p=data.constants["A_D"]
    dep=data.ref["depth_"+k]
    demand(depth.lo>0 and shift.lo>0,"positive depth")
    return dict(z=fmt(z.lo),l=l,**packed(delta=d,Tc=tc,Tm=tm,g_tc=coupling(m0),
                g_min=top.g,F_m=f,x_m=top.x,P_m=top.P,scaled_depth=depth,
                depth_error=depth-dep,scaled_shift=shift,shift_error=shift-p/b))


def ratio(data,s):
    t=data.t-s
    u=data.at(t,data.d)
    demand(u.s.F.hi<0 and u.mt.lo>0,"ordinary mixed entry")
    q=u.Q/(u.P*u.P)
    c=data.constants
    slope=(q-c["Q_over_P2"])/s
    return dict(s=fmt(s.lo),**packed(T=t,x=u.x,g=u.g,P=u.P,Q=u.Q,M_T=u.mt,
                scaled_P=u.P/s,scaled_Q=u.Q/(s*s),Q_over_P2=q,
                difference=q-c["Q_over_P2"],slope=slope,slope_error=slope-c["ratio_s"]))


def compute(data):
    ratios=[ratio(data,pt(f"1e-{j}")) for j in range(6,13)]
    demand(box(ratios[-1]["slope_error"]).mag()<scaled("1e-8"),"ratio derivative")
    sides=[]
    pairs=[]
    # For gamma<0 these two examples sit strictly inside same-order wings.
    jobs={-3:("1","-1","0"),-1:("1",),0:("1",),1:("1",),3:("1","-.25","0")}
    for j in (6,8,10,12):
        z=pt(f"1e-{j}")
        for l,choices in jobs.items():
            d=data.d+l*z
            demand((d-data.d).mag()<=INNER.hi,"inside complete subdomain")
            temps=turning_pair(data,d)
            if abs(l)==1:
                sides.append(side(data,d,z,l,temps))
            for value in choices:
                gamma=pt(value)
                row=pair(data,d,z,l,gamma,temps)
                pairs.append(row)
                expected=(["I","II"] if gamma.lo>0 else
                          ["I","I"] if gamma.hi<0 and l<0 else
                          ["II","II"] if gamma.hi<0 else
                          ["I","TC"] if l<0 else ["TC","II"])
                demand(row["order"]==expected,"predicted orders")
        print("finished",j,flush=True)
    ends=[p for p in pairs if p["z"]==fmt(pt("1e-12").lo)]
    demand(all(box(err).mag()<scaled("1e-6") for p in ends for err in p["error"].values()),
           "mixed crossover residual")
    for row in sides[-2:]:
        demand(max(box(row[k]).mag() for k in ("depth_error","shift_error"))
               <scaled("1e-7"),"side residual")
    return dict(ratios=ratios,sides=sides,pairs=pairs)


def run():
    data=verify_region()
    return dict(**provenance(SCRIPTS,(REGION,CHART,FOLD)),passed=True,**compute(data),
                scope="Uniformly excluded higher fields, exact infinite-chain enclosures. "
                      "Fixed coupling for each temperature pair. W/unit z, P/unit z, Q/unit z^2. "
                      "I first order, II continuous, TC quartic zero at a transverse crossing. "
                      "Numbers outside the verified temperature interval are not classified.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=SECTIONS)
    cli=parser.parse_args()
    if cli.output.exists():
        raise FileExistsError(cli.output)
    write(cli.output,run())
