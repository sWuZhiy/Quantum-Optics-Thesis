"""Join cold, stationary-arc and hot certificates, then invert a coupling strip."""
import argparse
from pathlib import Path

from ft_tc_bridge_thermal import response
from ft_tc_enclosure import I
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_rectangle import contiguous
from ft_tc_scale_field import point, box, provenance
from ft_tc_scale_series import root
from ft_tc_strong_chart import Strong, FIELDS
from ft_tc_strong_peaks import CODE, END, T0, pair, reference
from ft_tc_upper_join import verified

STRIPS = {"0.3985":(".547294",".000001",".89"),
          "0.3995":(".547545",".000002",".90")}


def solve(c,g,t):
    target = 1/(16*g*g)
    f = lambda t:c.arc(t)["M"]-target
    d = lambda t:c.arc(t)["Mt"]
    demand(f(I(t.lo)).hi<0<f(I(t.hi)).lo,"entry bracket")
    a = root(t,f,d)
    z = c.arc(a)
    h = lambda t:response(t,c.d).v-target
    w = lambda t:response(t,c.d).d
    lo,hi = map(point,(".355",".38"))
    demand(h(lo).lo>0>h(hi).hi,"exit bracket")
    for _ in range(9):
        m = (lo+hi)/2
        sign = h(m).sign()
        demand(sign,"bisection")
        if sign>0:
            lo = m
        else:
            hi = m
    b = root(I(lo.lo,hi.hi),h,w)
    demand(not h(b).sign() and not (g-z["g"]).sign() and
           a.hi<b.lo and z["Q"].lo>0 and w(b).hi<0,"orientation")
    return pair(dict(g=g,T=a,T_exit=b,P=z["P"],Q=z["Q"],phi=z["P"].sqrt(),
                     span=b-a))


def link(c,r,w,y,u):
    d = c.label
    demand(r["delta"]==w["delta"]==y["delta"]==u["delta"]==d and
           point(w["cut"]).lo==c.cut.lo==point(r["cut"]).lo and
           point(w["T_start"]).lo==T0.lo,"inputs")
    for par,key in zip(reference(c)[:3],("shift_through","shift_slope","shift_offset"),strict=True):
        demand(par.pair()==point(w[key]).pair(),"far-field comparison")
    top = box(r["T_plus"])
    demand(not (top-box(w["T_plus"])).sign() and top.hi<END.lo and
           not (box(r["g_lower"])-box(w["g_lower"])).sign() and
           box(w["F_T"]).lo>0 and box(w["a6"]).lo>0,"independent quartic root")
    contiguous(r["cells"],"T",T0.lo,END.hi)
    cold = {k:box(v) for k,v in y["values"].items()}
    a = c.arc(T0)
    demand(all(not (a[k]-cold[k]).sign() for k in ("M","P","g","x")) and
           not (a["Q"]-cold["abs_Q"]).sign() and cold["x"].lo>0 and
           cold["M"].lo>cold["alpha"].hi,"cold overlap")
    stations = r["stations"]
    p,q = stations["P"],stations["Q"]
    demand(cold["P"].hi<box(p["P"]).lo and cold["abs_Q"].hi<box(q["Q"]).lo
           and cold["M"].hi<box(p["M"]).lo and cold["g"].lo>box(p["g"]).hi,
           "cold dominance")
    demand(box(p["g"]).lo>box(q["g"]).hi>box(w["g_lower"]).hi and
           box(w["g_lower"]).lo>box(w["g_min"]).hi and
           box(w["T_exit"]).lo>box(w["T_min"]).hi>END.hi,"inlet or exit")
    center,tol,key = STRIPS[d]
    g,e = point(center),point(tol)
    joint = u["windows"][key]
    for threshold in (joint,u["windows"]["absolute"]):
        demand(threshold["exists"] and box(threshold["start"]["g"]).lo>(g+e).hi and
               box(threshold["end"]["g"]).hi<(g-e).lo,"strip containment")
    interval = I(box(joint["start"]["T"]).lo,box(joint["end"]["T"]).hi)
    examples = [solve(c,setting,interval) for setting in (g-e,g,g+e)]
    demand(all(box(x["T"]).lo>box(y["T"]).hi and box(x["T_exit"]).hi<box(y["T_exit"]).lo
               for x,y in zip(examples,examples[1:])),"strip orientation")
    return dict(delta=d,examples=examples,fraction=key,center=center,tolerance=tol,
                margin=pair(dict(P=box(p["P"])-cold["P"],Q=box(q["Q"])-cold["abs_Q"],
                                 g=cold["g"]-box(p["g"]))),
                min_shift=I(min(box(z["margin"]).lo for z in r["cells"] if "margin" in z)).pair())


def run(folder,order):
    files = [folder/(k+".json") for k in
             ("window","cold",f"moments{order}",f"peaks{order}",f"trade{order}")]
    outer,cold,data,peaks,trade = items = list(map(verified,files))
    demand(all(x["passed"] for x in items) and
           data["order"]==peaks["order"]==trade["order"]==order and
           box(cold["T"]).pair()==I(0,T0.lo).pair(),"certificates")
    labels = FIELDS[:2 if order==9 else 1]
    rows = [link(Strong(data,d),peaks["cases"][i],outer["sections"][i],
                 cold["cases"][i],trade["cases"][i]) for i,d in enumerate(labels)]
    return dict(**provenance((*CODE,"strong_join"),files),order=order,passed=True,cases=rows)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--order",type=int,required=True,choices=(9,10))
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result=run(args.input.resolve(),args.order)
    for row in result["cases"]:
        print(row["delta"],[(float(x["T"][0]),float(x["T_exit"][0])) for x in row["examples"]])
    write(args.output,result)
