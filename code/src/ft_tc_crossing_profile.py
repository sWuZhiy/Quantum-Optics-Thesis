"""Independent all-field enclosures inside both ordered windows."""
import argparse
from pathlib import Path

from ft_tc_crossing_fredholm import (
    I,S,ZERO,pt,mid,fmt,lower,upper,demand,Fredholm,inputs,SOURCES
)
from ft_tc_crossing_levels import approximate_station,value,separation,positive
from ft_tc_upper_join import verified,box
from ft_tc_scale_field import provenance
from ft_tc_global_report import write

CODE=(*SOURCES,"upper_join","crossing_levels","crossing_profile")
END=pt(".56")


def one(raw,d,g,t):
    z=Fredholm(raw,d,fmt(t.lo),jets=0)
    m=1/(16*g*g)
    demand((16*m*m*END).lo>S,"outer derivative")
    x=approximate_station(z,m,ZERO,pt(".032"),False)
    v=value(z,m,x)
    demand(v.hi<0,"inside phase")
    positive_out=z.level(m,END,upper(v))
    for r in (pt("1e-8"),pt("1e-7"),pt("5e-7"),pt("2e-6"),pt("5e-6"),pt("2e-5")):
        a,b=x-r,x+r
        if a.lo<=0:continue
        try:
            left=positive(positive_out,ZERO,a)
            right=positive(positive_out,b,END)
            sep=separation(z,m,b,b,upper(v))
            break
        except ArithmeticError:
            continue
    else:
        raise ArithmeticError("unresolved displacement")
    # A strictly lower scalar energy excludes the whole axis.
    for pad in ("1e-18","1e-17","1e-16","1e-15","1e-14","1e-13"):
        lo=lower(v)-pt(pad)
        try:
            all_x=positive(z.level(m,END,lo),ZERO,END)
            break
        except ArithmeticError:
            continue
    else:
        raise ArithmeticError("unresolved level")
    width=I(a.lo,b.hi)
    return dict(T=fmt(t.lo),trial=fmt(x.lo),x=width.pair(),P=(m*width).pair(),
                D=I(lo.lo,v.hi).pair(),upper_separation=fmt(sep.lo),
                counts=[left,right,all_x])


def run(raw,anchors):
    res=[]
    bands=verified(anchors)["bands"]
    for i,d in enumerate((".04",".05")):
        b=bands[i]
        demand(box(b["delta"]).pair()==pt(d).pair(),"longitudinal field")
        s=b["sections"][1]
        g=box(s["g"])
        l,u=(box(s[k]["T"]) for k in ("entry","exit"))
        points=[]
        for j in range(1,32):
            center=mid(l+(u-l)*j/32)
            t=I((center.lo//(S//10**12))*(S//10**12))
            demand(l.hi<t.lo<u.lo,"inclusion")
            row=one(raw,d,g,t)
            print(d,j,row["T"],row["trial"],flush=True)
            points.append(row)
        res.append(dict(d=d,g=g.pair(),points=points))
    return dict(**provenance(CODE,[anchors,*inputs(raw,"weak",8)]),passed=True,bands=res,
                scope="All x, discrete temperatures only. Root locations supplied independently.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("input","anchors","output"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    if a.output.exists():raise FileExistsError(a.output)
    write(a.output,run(a.input.resolve(),a.anchors.resolve()))
