"""Check the full near-field temperature interval including both sides of the maxima."""
import argparse
from pathlib import Path
from ft_tc_excess_near import (Anchored, Surface, CODE, BAND, START, FINISH, MAX_X,
    S, I, ZERO, fmt, scaled, point, box, pair, provenance, write, demand)
from ft_tc_rectangle import contiguous

WIN = {"P":box([".1246",".12515"]), "Q":box([".14725",".14985"])}
TURN = box([".158",".1658"])
COLD = scaled(".07")


def required(k,l,r):
    w = WIN[k]
    if k=="P" and r<=COLD:
        return None
    if r<=w.lo:
        return k+"t",1
    if l>=w.hi:
        return k+"t",-1
    demand(w.lo<=l<r<=w.hi,"seam")
    return k+"tt",-1


def leaf(c,l,r):
    t = I(l,r)
    s = c.at(t)
    f,ft = s.a[1][:2]
    z = dict(T=t,F=f,Ft=ft,Rxx=s.val(I(0,c.cut.hi),2))
    # Split the non-concave outer region to reduce interval dependency.
    ends = [c.cut.lo,scaled(".009"),scaled(".012"),scaled(".014"),MAX_X.hi]
    rx = [s.val(I(a,b),1) for a,b in zip(ends,ends[1:])]
    z["Rx_upper"] = I(max(v.hi for v in rx))
    if z["Rxx"].hi>=0 or z["Rx_upper"].hi>=0:
        return z,"x"
    if (f.hi>=0 if r<=TURN.lo else ft.lo<=0) or (l>=TURN.hi and f.lo<=0):
        return z,"quartic"
    if f.lo>0:
        return z,None
    z["Rt"] = s.val(I(0,c.cut.hi),0,1)
    if z["Rt"].lo<=0:
        return z,"Rt"
    a = c.arc(t)
    z.update({k:a[k] for k in ("x","P","Q","Pt","Ptt","Qt","Qtt","St")})
    if z["St"].lo<=0:
        return z,"St"
    for k in WIN:
        req = required(k,l,r)
        if req and z[req[0]].sign()!=req[1]:
            return z,req[0]
    return z,None


def cover(c):
    def visit(a,b,depth=0):
        try:
            z,err = leaf(c,a,b)
        except ArithmeticError:
            if depth>=13:
                raise
            z,err = {}, "arithmetic"
        if not err:
            return [z]
        if depth>=13:
            raise ArithmeticError(str((err,fmt(a),fmt(b),{k:list(map(float,x.pair()))
                                  for k,x in z.items()})))
        mid = (a+b)//2
        return visit(a,mid,depth+1)+visit(mid,b,depth+1)
    knots = {START.lo,FINISH.hi,TURN.lo,TURN.hi,COLD}
    for w in WIN.values():
        knots |= {w.lo,w.hi}
    knots.update(range(START.lo,FINISH.hi,scaled(".001")))
    edges = sorted(knots)
    rows = []
    for i,(l,r) in enumerate(zip(edges,edges[1:])):
        rows.extend(visit(l,r))
        if not i%20:
            print(fmt(l),len(rows),flush=True)
    contiguous([pair(y) for y in rows],"T",START.lo,FINISH.hi)
    dp = sum((I(z["T"].hi-z["T"].lo)*I(min(0,z["Pt"].lo) if z["T"].hi<=COLD
             else z["Pt"].lo) for z in rows if z["T"].hi<=WIN["P"].lo),ZERO)
    demand(dp.lo>0,"cold P integral")
    return dict(delta=c.d.pair(),cut=fmt(c.cut.lo),lower_P_rise=fmt(dp.lo),
                cells=[pair(z) for z in rows])


def run():
    family = Anchored()
    rows = [cover(Surface(family,BAND))]
    contiguous(rows,"delta",BAND.lo,BAND.hi)
    return dict(**provenance((*CODE,"excess_mid"),family.files),passed=True,
        delta=BAND.pair(),T=[fmt(START.lo),fmt(FINISH.hi)],max_x=fmt(MAX_X.hi),
        disks=family.disks,complex=family.proof,windows=pair(WIN),turn=TURN.pair(),
        rows=rows,scope="Near field only. Large x, colder and hotter T require other checks.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
