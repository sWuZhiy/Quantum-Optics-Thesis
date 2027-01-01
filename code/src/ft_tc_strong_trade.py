"""Trade-offs along a coexistence arc. All cuts are declared in advance.

Solve only on the Pareto interval. Monotonicity on either side of this
interval excludes any additional windows for the thresholds reported here.
"""
import argparse
from pathlib import Path

from ft_tc_enclosure import I, S
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, provenance
from ft_tc_scale_series import root
from ft_tc_strong_chart import Strong, FIELDS
from ft_tc_strong_peaks import CODE, pair
from ft_tc_upper_join import verified

ABS = {"0.3985":(".0008",".000002"),"0.3995":(".00035",".0000007")}
REL = (".85",".89",".90")
BASE = "2027-01-01-ft-tc-deep"


def solve(c,arc,key,target):
    f = lambda t:c.arc(t)[key]-target
    d = lambda t:c.arc(t)[key+"t"]
    a,b = arc
    rising = 1 if key=="Q" else -1
    demand(f(a).sign()==-rising and f(b).sign()==rising,"threshold bracket")
    for _ in range(6):
        m = I((a.lo+b.hi)//2)
        s = f(m).sign()
        if s==rising:
            b=m
        elif s:
            a=m
        else:
            break
    span = I(a.lo,b.hi)
    demand(d(span).sign()==rising,"monotonicity")
    t = root(span,f,d)
    z = c.arc(t)
    demand(not (z[key]-target).sign(),"window edge")
    return {k:z[k] for k in ("T","g","P","Q")}


def window(c,p,q,j,lp,lq):
    demand(p["Q"].hi<lq.lo and q["P"].hi<lp.lo,"must be interior")
    z = dict(target=pair(dict(P=lp,Q=lq)))
    if lp.lo>j["P"].hi and lq.lo>j["Q"].hi:
        return dict(**z,exists=False)
    t = (I(p["T"].hi),I(q["T"].lo))
    a = solve(c,t,"Q",lq)
    b = solve(c,t,"P",lp)
    demand(a["T"].hi<b["T"].lo and a["g"].lo>b["g"].hi,"joint overlap")
    return dict(**z,exists=True,start=pair(a),end=pair(b),
                span=pair(dict(dT=b["T"]-a["T"],dg=a["g"]-b["g"])))


def sizes(row):
    tag = row.get("stations",row)
    return {**{k:box(tag[k][k]) for k in ("P","Q")},
            **{k:box(row["metrics"][k]) for k in
               ("dg","dT","P_contrast","Q_contrast","abs_dP","abs_dQ")}}


def report(c,r,base):
    d = r["delta"]
    p,q,j = ({k:box(z[k]) for k in ("T","g","P","Q")}
             for z in (r["stations"][k] for k in ("P","Q","joint")))
    settings = {v:window(c,p,q,j,point(v)*p["P"],point(v)*q["Q"]) for v in REL}
    settings["absolute"] = window(c,p,q,j,*map(point,ABS[d]))
    demand(all(z["exists"] for k,z in settings.items() if k!=".90"),"visibility")
    s0,s1 = sizes(base),sizes(r)
    ratios = {k:s1[k]/s0[k] for k in s0}
    demand(min(y.lo for y in ratios.values())>S,"enhancement")
    ac = {k:box(r["stations"][k]["N_thermal"]) for k in ("P","Q")}
    return dict(delta=d,windows=settings,over_40005=pair(ratios),thermal=pair(ac))


def compare(data,old,label):
    c,d = (Strong(obj,label) for obj in (data,old))
    modes=0
    for a,b in zip(c.poly[:d.order],d.poly,strict=True):
        for x,y in zip(a[0],b[0],strict=True):
            demand(not (x-y).sign(),"adjacent ring mismatch")
            modes+=1
    spots = []
    for t in (".06",".095271",".125",".131237",".143123",".148"):
        x,y = (obj.arc(point(t)) for obj in (c,d))
        for key in x:
            demand(not (x[key]-y[key]).sign(),"arc mismatch "+key)
        spots.append(t)
    return dict(modes=modes,spots=spots)


def run(folder,order):
    files = [folder.parent/BASE/"series10.json",
        *(folder/f"moments{k}.json" for k in (order-1,order)),folder/f"peaks{order}.json"]
    old,previous,data,peaks = map(verified,files)
    demand(old["cases"][0]["delta"]=="0.40005" and
           peaks["order"]==order==data["order"] and previous["order"]==order-1,"sources")
    rows = []
    for row in peaks["cases"]:
        label = row["delta"]
        z = report(Strong(data,label),row,old["cases"][0])
        z["check"] = compare(data,previous,label)
        rows.append(z)
    if order==10:
        files.append(folder/"peaks9.json")
        a,b = peaks["cases"][0],verified(files[-1])["cases"][0]
        for k in a["stations"]:
            for key in ("T","g","P","Q","x"):
                demand(not (box(a["stations"][k][key])-box(b["stations"][k][key])).sign(),
                       "peak mismatch "+k+" "+key)
        demand(a["delta"]==b["delta"]==FIELDS[0],"field")
        widths = [box(r["metrics"]["dg"]) for r in (b,a)]
        shrink = (widths[0].hi-widths[0].lo)//(widths[1].hi-widths[1].lo)
        demand(shrink>1,"refinement")
    else:
        shrink=None
        p,q = peaks["cases"]
        demand([p["delta"],q["delta"]]==list(FIELDS),"fields")
        demand(all(v.lo>sizes(q)[k].hi for k,v in sizes(p).items()),"relative ordering")
    return dict(**provenance((*CODE,"strong_trade"),files),passed=True,
                order=order,cases=rows,dg_width_gain=shrink)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--order",type=int,required=True,choices=(9,10))
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    r = run(args.input.resolve(),args.order)
    for row in r["cases"]:
        for k,v in row["windows"].items():
            print(row["delta"],k,*( [float(v[j]["T"][0]) for j in ("start","end")]
                                    if v["exists"] else ["empty"]))
    write(args.output,r)
