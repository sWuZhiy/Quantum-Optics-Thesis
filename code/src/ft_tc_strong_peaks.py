"""Isolate the two maxima and the max-min operating temperature, on the ordered arc.

The distant-field inequalities and the cold end of each section are joined
independently. No inference about global coexistence is made by this file alone.
"""
import argparse
from pathlib import Path

from ft_tc_enclosure import ZERO, I, S, fmt
from ft_tc_global_report import write
from ft_tc_low_peaks import check, pair, peak, MODULES as SOURCE
from ft_tc_open_trace import demand
from ft_tc_rectangle import contiguous
from ft_tc_scale_field import box, point, power, provenance
from ft_tc_scale_series import root, mid, intersect
from ft_tc_strong_chart import Strong, MODULES, FIELDS, CUT, remainder, pm
from ft_tc_upper_join import verified

CODE = tuple(dict.fromkeys((*MODULES,*SOURCE,"strong_peaks")))
T0 = point(".06")
END = point(".16")
REF = {"0.3985":(".15",".004",".000038",".158",".159"),
       "0.3995":(".142",".0016",".0000152",".149",".15")}


def reference(c):
    return tuple(map(point,REF[c.label]))


def transition(c):
    _,_,_,a,b = reference(c)
    val = lambda t:c.at(t).a[1][0]
    der = lambda t:c.at(t).a[1][1]
    span = I(a.lo,b.hi)
    demand(val(a).hi<0<val(b).lo and der(span).lo>0,"quartic")
    t = root(span,val,der)
    demand(not val(t).sign(),"quartic root")
    return t


def cover(c,edge):
    """Incl. one-sided continuations of the stationary arc at its upper end."""
    split,x0,eta,low,_ = reference(c)
    u = I(0,c.cut.hi)
    cells = []

    def visit(l,r,depth):
        t = I(l,r)
        s = c.at(t)
        f,ft = s.a[1][:2]
        z = dict(T=t,F=f,Ft=ft,Rxx=s.val(u,2),Rx_end=s.val(c.cut,1))
        ok = z["Rxx"].hi<0 and z["Rx_end"].hi<0
        ok &= f.hi<0 if r<=low.lo else ft.lo>0
        if r<=split.lo:
            # R(x0)-A, with the leading linear terms cancelled.
            y = ZERO
            for a in reversed(s.a[2:]):
                y = x0*y-a[0]
            z["margin"] = x0*(eta+x0*y)+pm(s.radius[0]*remainder(len(s.a),x0,0,s.h))
            ok &= z["margin"].lo>0
        if r<=edge.hi:
            z["Rt"] = s.val(u,0,1)
            ok &= z["Rt"].lo>0
            if ok:
                arc = c.arc(t)
                for k in ("St","Pt","Qt","Ptt","Qtt"):
                    z[k] = arc[k]
                ok &= z["St"].lo>0 and all(z[k+"t"].sign() or z[k+"tt"].hi<0 for k in ("P","Q"))
        if not ok:
            demand(depth<16,"subdivision "+str(pair(z)))
            m = mid(t).lo
            visit(l,m,depth+1)
            visit(m,r,depth+1)
        else:
            cells.append(pair(z))
    knots = sorted(set([T0.lo+(END.hi-T0.lo)*i//100 for i in range(101)]+
                       [edge.hi,split.lo,low.lo]))
    for l,r in zip(knots,knots[1:]):
        visit(l,r,0)
    contiguous(cells,"T",T0.lo,END.hi)
    arc = [row for row in cells if "St" in row]
    contiguous(arc,"T",T0.lo,edge.hi)
    for k in ("Pt","Qt"):
        demand(box(arc[0][k]).lo>0>box(arc[-1][k]).hi,"boundary slope")
    return cells,arc


def bounds(c,z):
    t,x = z["T"],z["x"]
    cap = point(".00001")
    span = t+I(-cap.hi,cap.hi)
    split,x0,eta,_,_ = reference(c)
    s,w = c.at(t),c.at(span)
    gap = s.gain(mid(x))
    tail = -w.a[0][1]
    if span.hi<=split.lo:
        gap -= x0*(-s.a[1][0]-eta)
        tail -= x0*w.a[1][1]
    else:
        demand(span.lo>=split.hi,"switch at station")
    u = I(0,c.cut.hi)
    curv = -w.val(u,2)
    rt = w.val(u,0,1)
    dx = rt+u*w.val(u,1,1)
    demand(min(curv.lo,gap.lo,tail.lo,rt.lo,dx.lo)>0 and span.lo>T0.hi and
           w.a[1][0].hi<0,"station envelope")
    return pair(dict(t=t,g=z["g"],p=z["P"],x=x,cut=c.cut,c=curv,
                     rt=I(max(rt.mag(),dx.mag(),tail.mag())),cap=cap,
                     gap=gap,tail_t=I(tail.mag())))


def compromise(c,p,q):
    # On the Pareto interval, P/Pmax decreases and Q/Qmax increases.
    t = I(p["T"].hi,q["T"].lo)
    f = lambda t:c.arc(t)["P"]/p["P"]-c.arc(t)["Q"]/q["Q"]
    d = lambda t:c.arc(t)["Pt"]/p["P"]-c.arc(t)["Qt"]/q["Q"]
    demand(f(I(t.lo)).lo>0>f(I(t.hi)).hi,"trade-off")
    for _ in range(7):
        m = mid(t)
        sign = f(m).sign()
        if not sign:
            break
        t = I(m.lo,t.hi) if sign>0 else I(t.lo,m.hi)
    z = c.arc(root(t,f,d))
    z["fraction"] = intersect(z["P"]/p["P"],z["Q"]/q["Q"])
    return z


def case(data,label):
    c = Strong(data,label)
    edge = transition(c)
    cells,arc = cover(c,edge)
    p,q = (peak(c,k,arc) for k in ("P","Q"))
    dg,dt = p["g"]-q["g"],q["T"]-p["T"]
    cp,cq = 1-q["P"]/p["P"],1-p["Q"]/q["Q"]
    demand(min(dg.lo,dt.lo,cp.lo,cq.lo)>0,"separation")
    joint = compromise(c,p,q)
    stations = {tag:dict(**pair(z),bounds=bounds(c,z),tag=tag,label=label)
                for tag,z in (("P",p),("Q",q),("joint",joint))}
    return dict(delta=label,cut=CUT[label],stations=stations,
                T_plus=edge.pair(),g_lower=(1/(4*(-c.at(edge).a[0][0]).sqrt())).pair(),
                metrics=pair(dict(dg=dg,dT=dt,P_contrast=cp,Q_contrast=cq,
                     g_ppm=1000000*dg/p["g"],abs_dQ=q["Q"]-p["Q"],abs_dP=p["P"]-q["P"])),
                checks=check(c),contours=c.proof,cells=cells)


def run(folder,order):
    f = folder/f"moments{order}.json"
    data = verified(f)
    demand(order==data["order"],"order")
    cases = [case(data,label) for label in FIELDS[:2 if order<10 else 1]]
    return dict(**provenance(CODE,[f]),passed=True,cases=cases,order=order,
                domain=[fmt(T0.lo),fmt(END.hi)],reference=REF)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--order",type=int,required=True,choices=(9,10))
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    record = run(args.input.resolve(),args.order)
    for row in record["cases"]:
        print(row["delta"],len(row["cells"]),[(k,mid(box(z["T"])).lo/S)
              for k,z in row["stations"].items()])
    write(args.output,record)
