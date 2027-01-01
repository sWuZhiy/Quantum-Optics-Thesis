"""Global classification for d in [.4001,.40026], including the zero-width fold."""
import argparse
import json
from pathlib import Path

from ft_tc_crossing_strip_fold_local import FoldStrip, FoldSlope, Family, FOLD
from ft_tc_crossing_strip_local import (BASE, START, FINISH, CUT, MAX_X, I, S,
                                        CODE, demand, fmt, scaled, point, box)
from ft_tc_crossing_strip_join import BRIDGE, check_bridge
from ft_tc_crossing_strip_shift import partials, envelope
from ft_tc_crossing_strip_order import bending
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_rectangle import contiguous
from ft_tc_scale_field import provenance
from ft_tc_scale_series import root
from ft_tc_upper_join import verified

MODULES = (*CODE,"crossing_strip_fold_local","crossing_strip_fold_peaks",
           "crossing_strip_join","crossing_strip_order","crossing_strip_shift","low_peaks")
WINDOWS = dict(P=box([".1254",".1258"]),Q=box([".1248",".131"]))
TEMP = box([".1",".139"])
TURN = box([".1248",".126"])
PREVIOUS = BASE.parent/"2027-01-01-ft-tc-scaling"/"fold.json"


def checks(z):
    l,r = z["T"].lo,z["T"].hi
    if max(z["Rxx"].hi,z["Rx_band"].hi)>=0 or z["Fd"].lo<=0:
        return False
    if (r<=TEMP.lo or l>=TEMP.hi) and z["F"].lo<=0:
        return False
    if r<=TURN.lo:
        if z["Ft"].hi>=0:
            return False
    elif l>=TURN.hi:
        if z["Ft"].lo<=0:
            return False
    elif z["Ftt"].lo<=0:
        return False
    if z["F"].lo>0:
        return True
    if "Mt" not in z or min(z[k].lo for k in ("St","Rt","Mt"))<=0:
        return False
    for k,v in WINDOWS.items():
        if r<=v.lo:
            if z[k+"t"].lo<=0:
                return False
        elif l>=v.hi:
            if z[k+"t"].hi>=0:
                return False
        else:
            if z[k+"tt"].hi>=0 or z[k+"_Td"].sign()!=(1 if k=="P" else -1):
                return False
        if z[k+"_d"].hi>=0:
            return False
    return True


def cover(c,w):
    def visit(l,r,depth=0):
        t = I(l,r)
        s = c.at(t)
        f,ft,ftt = s.a[1][:3]
        z = dict(T=t,F=f,Ft=ft,Ftt=ftt,Fd=w.at(t).a[1][0],Rxx=s.val(I(0,CUT.hi),2),
                 Rx_band=s.val(I(CUT.lo,MAX_X.hi),1))
        if f.lo<=0 and z["Rxx"].hi<0 and z["Rx_band"].hi<0:
            z["Rt"] = s.val(I(0,CUT.hi),0,1)
            if z["Rt"].lo>0:
                v = partials(c,w,t)
                v.pop("T")
                z.update(v)
        if checks(z):
            return [z]
        demand(depth<15,"fold interval "+str(pair(z)))
        m = (l+r)//2
        return visit(l,m,depth+1)+visit(m,r,depth+1)
    cuts = set(range(START.lo,FINISH.hi,scaled(".001")))|{FINISH.hi}
    for v in (TEMP,TURN,*WINDOWS.values()):
        cuts.update([v.lo,v.hi])
    points = sorted(cuts)
    return [cell for l,r in zip(points,points[1:]) for cell in visit(l,r)]


def audit(rows):
    contiguous([pair(v) for v in rows],"T",START.lo,FINISH.hi)
    for v in (TEMP,TURN,*WINDOWS.values()):
        for t in (v.lo,v.hi):
            demand(any(r["T"].lo==t for r in rows),"temperature seam")
    demand(all(checks(r) for r in rows),"fold conditions")
    active = [v for v in rows if v["F"].lo<=0]
    minima = {k:fmt(min(v[k].lo for v in active)) for k in ("Rt","Mt","St","Fd")}
    for k,span in WINDOWS.items():
        group = [v for v in active if span.lo<=v["T"].lo<v["T"].hi<=span.hi]
        minima[k+"_concavity"] = fmt(min(-v[k+"tt"].hi for v in group))
        minima[k+"_decrease"] = fmt(min(-v[k+"_d"].hi for v in group))
    curve = bending(dict(cells=list(map(pair,rows)),sectors={"P":dict(T=WINDOWS["P"].pair())}))
    return dict(cells=len(rows),active=len(active),margins=minima,bending=curve)


def minimum(c):
    f = lambda t:c.at(t).a[1]
    demand(f(I(TURN.lo))[1].hi<0<f(I(TURN.hi))[1].lo,"minimum bracket")
    t = root(TURN,lambda v:f(v)[1],lambda v:f(v)[2])
    demand(f(t)[2].lo>0,"minimum curvature")
    return t,f(t)[0]


def locate(family,old):
    # This independent interpolation only needs to enclose the established box.
    d = box([".4002585147",".400258515"])
    a = []
    for u,sign in ((I(d.lo),-1),(I(d.hi),1)):
        t,f = minimum(FoldStrip(family,u))
        demand(f.sign()==sign,"fold bracket")
        a.append(pair(dict(d=u,t=t,F=f)))
    c = FoldStrip(family,d)
    t,f = minimum(c)
    g = 1/(4*c.at(t).val(I(0)).sqrt())
    for name,new in (("d",d),("t",t),("g",g)):
        p = box(old[name])
        demand(new.lo<p.lo<=p.hi<new.hi,"old fold "+name)
    return dict(bounds=pair(dict(d=d,t=t,g=g)),ends=a,legacy=old)


def run(folder):
    family = Family(folder)
    inputs = [folder/"fold"/(k+".json") for k in ("bounds","cold")]
    files = [*inputs,PREVIOUS,BRIDGE,*family.files]
    src = provenance(MODULES,files)
    bounds,cold,prev = map(verified,files[:3])
    demand(bounds["passed"] and cold["passed"] and prev["passed"] and
           bounds["delta"]==FOLD.pair() and box(cold["delta"]).lo<=FOLD.lo and
           box(cold["delta"]).hi==FOLD.hi and scaled(cold["above_point4001_min_F"])>0,
           "input domains")
    demand(box(cold["T"]).lo==0 and box(cold["T"]).hi==START.lo and
           box(bounds["far_T"]).lo==START.lo and box(bounds["far_T"]).hi==FINISH.hi and
           scaled(bounds["x_min"])==MAX_X.lo and bounds["hot_beta"]==["0","16/3"],"seams")
    bridge = check_bridge()
    demand(scaled(json.loads(BRIDGE.read_bytes())["model"]["bounds"][-1])>=FOLD.hi,"bridge")
    c,w = FoldStrip(family,FOLD),FoldSlope(family,FOLD)
    rows = cover(c,w)
    report = audit(rows)
    tip = locate(family,prev["limits"])
    demand(src["hashes"]==provenance(MODULES,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=FOLD.pair(),T=["0","infinity"],x=["0","infinity"],
                active_T=TEMP.pair(),windows=pair(WINDOWS),tip=tip,report=report,
                bridge=bridge,cells=[pair(z) for z in rows],
                scope="Strict P then Q until the fold, no positive jump at or beyond the fold. "
                      "All positive-field global coexistence has Q>0.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
