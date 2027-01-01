"""The final half-step to d=.4, including the near-vanishing cold quartic."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_local import (Family, START, FINISH, CUT,
                                        CODE, MAX_X, S, I, ZERO, demand, scaled, fmt, point)
from ft_tc_global_report import write
from ft_tc_crossing_strip_edge_local import EdgeStrip, EdgeSlope, EDGE
from ft_tc_low_peaks import pair
from ft_tc_rectangle import contiguous
from ft_tc_scale_field import box, power, provenance

MODULES = (*CODE,"low_peaks","crossing_strip_shift","crossing_strip_edge_local",
           "crossing_strip_edge_peaks")
WINDOWS = dict(P=box([".1248",".1258"]),Q=box([".131",".139"]))
TURN = box([".14",".15"])


def requirement(k,left,right):
    a = WINDOWS[k]
    if right<=a.lo:
        return k+"t",1
    if left>=a.hi:
        return k+"t",-1
    demand(a.lo<=left<=right<=a.hi,"stationary seam")
    return k+"tt",-1


def cover(chart,partial,edge):
    u = I(0,CUT.hi)
    band = I(CUT.lo,MAX_X.hi)
    def visit(l,r,depth=0):
        t = I(l,r)
        s = chart.at(t)
        f,ft = s.a[1][:2]
        z = dict(T=t,F=f,Ft=ft,Rxx=s.val(u,2),Rx_band=s.val(band,1))
        ok = z["Rxx"].hi<0 and z["Rx_band"].hi<0
        if r<=TURN.lo and f.hi>=0:
            fd = partial.at(t).a[1][0]
            fe = edge.at(t).a[1][0]
            z.update(Fd=fd,F_edge=fe)
            ok &= fd.lo>0 and fe.hi<0
        if l>=TURN.lo:
            ok &= ft.lo>0
        if l>=TURN.hi:
            ok &= f.lo>0
        if ok and f.lo<=0:
            z["Rt"] = s.val(u,0,1)
            ok = z["Rt"].lo>0
            if ok:
                a = chart.arc(t)
                z.update({k:a[k] for k in ("St","Pt","Ptt","Qt","Qtt","Mt","g","x","P","Q")})
                ok = z["St"].lo>0
                for k in ("P","Q"):
                    key,sign = requirement(k,l,r)
                    ok &= z[key].sign()==sign
        if ok:
            return [z]
        demand(depth<17,"unresolved "+str(pair(z)))
        m = (l+r)//2
        return visit(l,m,depth+1)+visit(m,r,depth+1)
    knots = set(range(START.lo,FINISH.hi,scaled(".001")))|{FINISH.hi,TURN.lo,TURN.hi}
    for a in WINDOWS.values():
        knots |= {a.lo,a.hi}
    knots = sorted(knots)
    rows = []
    for i,(l,r) in enumerate(zip(knots,knots[1:])):
        rows.extend(visit(l,r))
        if i%10==0:
            print(fmt(r),len(rows),flush=True)
    return rows


def audit(rows):
    contiguous([pair(v) for v in rows],"T",START.lo,FINISH.hi)
    p,q = WINDOWS.values()
    demand(START.hi<p.lo<p.hi<q.lo<q.hi<TURN.lo<TURN.hi<FINISH.lo,"orientation")
    sectors = {}
    for k,a in WINDOWS.items():
        z = [r for r in rows if a.lo<=r["T"].lo<r["T"].hi<=a.hi]
        contiguous([pair(v) for v in z],"T",a.lo,a.hi)
        sectors[k] = {name:I(min(v[name].lo for v in z),max(v[name].hi for v in z))
                      for name in ("T","x","P","Q","g",k+"tt")}
    integral = dict(dP=ZERO,dQ=ZERO,dg=ZERO)
    for row in rows:
        l,r = row["T"].lo,row["T"].hi
        demand(row["Rxx"].hi<0 and row["Rx_band"].hi<0,"nonconcave")
        demand(r<=TURN.lo or l>=TURN.lo,"turn seam")
        if r<=TURN.lo:
            demand(row["F"].hi<0 or (row["Fd"].lo>0 and row["F_edge"].hi<0),"quartic")
        else:
            demand(row["Ft"].lo>0,"upper crossing")
        if l>=TURN.hi:
            demand(row["F"].lo>0,"positive branch")
        if row["F"].lo<=0:
            demand(min(row[x].lo for x in ("Rt","St","Mt"))>0,"orientation")
            for k in WINDOWS:
                key,sign = requirement(k,l,r)
                demand(row[key].sign()==sign,"peak order")
        if p.hi<=l<r<=q.lo:
            dt = I(r-l)
            integral["dP"] -= dt*row["Pt"]
            integral["dQ"] += dt*row["Qt"]
            integral["dg"] += dt*8*power(row["g"],3)*row["Mt"]
    # Discard the upper ends. Unintegrated sub-arcs also contribute positively.
    integral["dT"] = I(q.lo-p.hi)
    integral["relative_P"] = integral["dP"]/sectors["P"]["P"]
    integral["relative_Q"] = integral["dQ"]/sectors["Q"]["Q"]
    demand(min(v.lo for v in integral.values())>0,"strict separation")
    return dict(sectors={k:pair(v) for k,v in sectors.items()},
                lower={k:fmt(v.lo) for k,v in integral.items()})


def run(folder):
    family = Family(folder)
    info = provenance(MODULES,family.files)
    c = EdgeStrip(family,EDGE)
    rows = cover(c,EdgeSlope(family,EDGE),EdgeStrip(family,I(EDGE.hi)))
    result = audit(rows)
    demand(info["hashes"]==provenance(MODULES,family.files)["hashes"],"source drift")
    return dict(**info,passed=True,delta=EDGE.pair(),cut=fmt(CUT.lo),upper_x=fmt(MAX_X.hi),
                T=[fmt(START.lo),fmt(FINISH.hi)],T_star=TURN.pair(),**result,
                contours=family.proof,cells=[pair(r) for r in rows],
                scope="Maxima on 0<=x<=upper_x. The far field, colder and hotter strips are separate.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
