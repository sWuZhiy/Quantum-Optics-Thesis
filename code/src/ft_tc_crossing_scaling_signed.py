"""Warm exit and cubic cancellation on the full finite quantum ring.

Both signs share the same certified bridge integral.  A cubic cancellation
sets g through the exact infinite-chain M(t); this is not a rounded g.
"""
import argparse
from pathlib import Path

from ft_tc_crossing_scaling import (pt,mid,power,packed,FOLD,CHART,FOLDER)
from ft_tc_crossing_scaling_region import REGION,verify_region
from ft_tc_crossing_scaling_sections import SCRIPTS,find_root,cost
from ft_tc_crossing_scaling_tuned import TUNED
from ft_tc_crossing_scaling_quantum import (
    Tight,one,size,WINDOW,QUANTUM,spectral,STEP,SLACK,BRIDGE,CORE)
from ft_tc_enclosure import ZERO,fmt,scaled
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified,box

SIGNED=FOLDER/"signed.json"
TARGETS=(
    ("1e-10","131.35","131.43"),
    ("1e-11","131.386","131.389"),
    ("1e-12","131.387","131.388"),
)

def anchor(data,key,sref):
    data.chart=Tight()
    k=data.constants
    case=verified(TUNED)["cases"][key]
    degree=case["p"]
    sign=box(case["value"]).sign()
    offset=sum((box(h)*power(sref,i+1) for i,h in enumerate(case["terms"])),ZERO)
    d=mid(data.d+offset)
    request=data.change(d)-sref
    base=data.at(request,d)
    if degree==2:
        g=mid(base.g)
        m=cost(g)
        turn=data.turn(d)
        t=find_root(data,d,turn,m,-sign)
        active=data.at(t,d)
    else:
        g,m,t,active=base.g,base.value,request,base
    b=k["B_first"]
    eps=sign*active.mt/b
    x=active.x
    jump=m*x
    heat=sign*active.Q
    cold,hot=(mid(t+side*WINDOW*eps) for side in (-1,1))
    demand(active.s.F.hi<0 and eps.lo>0 and g.hi<scaled(".43")
           and jump.lo>scaled("1e-12") and heat.lo>scaled("1e-52") and
           cold.hi<t.lo and hot.lo>t.hi,"sample")
    return dict(sref=sref,d=d,g=g,m=m,t=t,b=b,eps=eps,x=x,jump=jump,heat=heat,
                T_cold=cold,T_hot=hot,cold=cold.inv(),hot=hot.inv(),
                M_T=active.mt,Q=active.Q)


def band(data,p,implicit,a,c,passes):
    counts=[size(p,z) for z in (a,c)]
    cold=one(data,p,p["cold"],counts,integrated=implicit)
    hot=one(data,p,p["hot"],counts,integrated=implicit)
    sign=p["Q"].sign()
    y=sign*(box(hot["Y"])-box(cold["Y"]))
    u=box(hot["U"])-box(cold["U"])
    demand((y-1).mag()<scaled(".05") and
           ((u-1).mag()<scaled(".05") if passes else u.hi<scaled(".95")),
           "joint test")
    def actual(n):
        return n*p["eps"]*p["eps"]*p["x"]*p["b"]/p["t"]
    return dict(requested=[a,c],N=counts,lower_c=actual(counts[0]).pair(),
                upper_c=actual(counts[1]).pair(),cold=cold,hot=hot,
                Y_oriented=y.pair(),U=u.pair(),simultaneous=passes)


def run():
    data=verify_region()
    ref=verified(QUANTUM)
    demand(ref["passed"] and spectral()==ref["spectral"],"bridge cert")
    cases={}
    for name in ("line","flat","cubic"):
        implicit=name!="line"
        rows=[]
        for scale,l,r in TARGETS:
            p=anchor(data,name,pt(scale))
            low=band(data,p,implicit,"120",l,False)
            high=band(data,p,implicit,r,"144",True)
            demand(low["N"][-1]<high["N"][0] and p["Q"].sign()==(1 if name=="cubic" else -1),
                   "orientation")
            rows.append(dict(parameters=packed(**p),below=low,above=high))
            print(name,scale,float(low["U"][1]),float(high["U"][0]),flush=True)
        cases[name]=dict(rows=rows,implicit=implicit,secant="1e-80" if implicit else fmt(STEP.lo))
    return dict(**provenance((*SCRIPTS,"crossing_scaling_tuned","crossing_scaling_quantum",
                           "crossing_scaling_signed"),(FOLD,CHART,REGION,TUNED,QUANTUM)),
                passed=True,cases=cases,bridge=BRIDGE,core=CORE,
                **packed(slack=SLACK,window=WINDOW),
                scope="Y_oriented is sign(Q)*(Y_hot-Y_cold)/P. U always uses hot minus cold "
                      "and |Q| with the zero-field background removed. For flat and cubic, "
                      "g is implicit, m=M(t) exactly with t=T_c(d)-sref. No decimal g is "
                      "asserted to substitute for it.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=SIGNED)
    cli=parser.parse_args()
    if cli.output.exists():
        raise FileExistsError(cli.output)
    write(cli.output,run())
