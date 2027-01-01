"""Order diagnostics for peak losses versus the two squared relative distances."""
import argparse
from functools import lru_cache
from pathlib import Path

from ft_tc_crossing_strip_fold_loss import (SOURCES, Family, FoldStrip, FoldSlope, Signed,
    FOLD, ZERO, ONE, I, S, scaled, fmt, point, box, pair, partials, peak, upper, upper_box,
    intersect, power, shape, speed, pieces, verified, provenance, write, contiguous, demand)


def prior(folder):
    docs = [verified(folder/(f+".json")) for f in ("order","upper-join")]
    result = []
    for i,n in enumerate(("shift","edge-shift","upper-shift")):
        data = verified(folder/(n+".json"))
        span = box(data["delta"])
        contiguous(data["cells"],"delta",span.lo,span.hi)
        group = docs[0] if i<2 else docs[1]["order"]
        theta = {tuple(y["delta"]):y["bounds"] for y in group["cells"]}
        if i:
            anchor = data["anchor"]["values"]
            c = [box(anchor["contrast_"+k]) for k in ("P","Q")]
        margins = []
        for r in reversed(data["cells"]):
            p,q = r["P"],r["Q"]
            d = box(r["delta"])
            a = 1-box(q["P"])/box(p["P"])
            b = 1-box(p["Q"])/box(q["Q"])
            if i:
                u,v = [box(r["derivatives"]["contrast_"+k]) for k in ("P","Q")]
                h = I(d.lo-d.hi,0)
                a = intersect(a,c[0]+h*u)
                b = intersect(b,c[1]+h*v)
                c = [intersect(a,c[0]+I(h.lo)*u),intersect(b,c[1]+I(h.lo)*v)]
            t = theta[tuple(r["delta"])]
            x,y = power(box(t["theta_g"]),2),power(box(t["theta_T"]),2)
            margins.append(((a-x).lo,(y-a).lo,(b-y).lo))
        vals = [min(g) for g in zip(*margins)]
        demand(min(vals)>0,"earlier inequalities")
        result.append(dict(delta=span.pair(),cells=len(margins),
                           P_g=fmt(vals[0]),T_P=fmt(vals[1]),Q_T=fmt(vals[2])))
    contiguous(result,"delta",scaled(".3985"),FOLD.lo)
    return result


def coordinates(family,d,tip):
    c,w = Signed(FoldStrip(family,d)),Signed(FoldSlope(family,d))
    p,q = [peak(c,w,j) for j in ("P","Q")]
    e = upper_box(family,d,tip)
    a,b = c.at(e).val,w.at(e).val
    g = 1/(4*a(ZERO).sqrt())
    al = (e-p["T"])
    de = -b(ZERO,1)/a(ZERO,1,1)
    tt = (q["T"]-p["T"])/al
    tg = (p["g"]-q["g"])/(p["g"]-g)
    dt = (q["dT"]-p["dT"]-tt*(de-p["dT"]))/al
    cp = 1-q["P"]/p["P"]
    cq = 1-p["Q"]/q["Q"]
    z = q["Q"]*(1-tt*tt)-p["Q"]
    slope = q["dPeak"]*(1-tt*tt)-2*q["Q"]*tt*dt-p["Q_d"]-p["Qt"]*p["dT"]
    return dict(C_P=cp,C_Q=cq,theta_T2=tt*tt,theta_g2=tg*tg,Z=z,slope=slope)


@lru_cache(maxsize=1024)
def anchor(family,v):
    return coordinates(family,I(v),None)


def ordered(family,d):
    a,b = [anchor(family,x) for x in (d.lo,d.hi)]
    c = {k:I(b[k].lo,a[k].hi) for k in ("C_P","C_Q","theta_T2","theta_g2")}
    r = dict(P_g=c["C_P"]-c["theta_g2"],T_P=c["theta_T2"]-c["C_P"],
             Q_T=c["C_Q"]-c["theta_T2"])
    return c,r

def tail(family,r,n=80):
    d = box(r["delta"])
    p = box(r["T_P"])
    s = box(r["far"]["T_star"])
    U,v = box(r["far"]["U"]),box(r["near"]["v"])
    theta = box(r["far"]["theta_T"])
    G = box(r["penalties"]["C_Q_minus_C_P_per_gap2"])
    c = Signed(FoldStrip(family,d))
    ks,vs=[],[]
    for t,_,_,_ in pieces(I(p.lo),I(s.hi),n):
        a = c.arc(t)
        K,_ = shape(c,a)
        S = t*a["Mt"]/a["M"]
        V = a["g"]*(t*a["St"]-S-S*S/2)/(2*t*t)
        ks.append(K)
        vs.append(V)
    J = I(min(y.lo for y in ks),max(y.hi for y in ks))/6
    L = I(min(y.lo for y in vs),max(y.hi for y in vs))/2
    a = c.arc(p)
    B = intersect(box(r["far"]["B"]),-a["Ptt"]/2+U*J)
    W = intersect(box(r["far"]["W"]),speed(a)+U*L)
    z = L/W*(1+v/W)-J/B
    b = J/B*(1-theta)-U*G
    return dict(J=J,L=L,B=B,W=W,P_g=z,T_P=J/B,T_Q=b)

SWITCH = box([".400189401",".400189408"])
LAST = scaled(".40024")


def direct(family):
    def visit(l,h,depth=0):
        d = I(l,h)
        c,r = ordered(family,d)
        pos = min(r["P_g"].lo,r["T_P"].lo)>0
        def result(kind,**kw):
            return [dict(delta=d.pair(),geometry=pair(c),margins=pair(r),
                         reason=kind,**kw)]
        want = 1 if h<=SWITCH.lo else -1 if l>=SWITCH.hi else 0
        if pos and want and r["Q_T"].sign()==want:
            return result("separate")
        if pos and (not want or scaled(".400178")<=l<=scaled(".4002")) and h-l<=scaled(".000001"):
            a,b = anchor(family,l),anchor(family,h)
            f = coordinates(family,d,None)
            # Z=Q_max*(C_Q-theta_T^2); use the unnormalized derivative
            if f["slope"].hi<0 and a["Z"].sign()==(want or 1) and b["Z"].sign()==(want or -1):
                return result("slope",Z_left=a["Z"].pair(),Z_right=b["Z"].pair(),
                              Z_d=f["slope"].pair())
        demand(depth<12,"direct subdivision")
        m = (l+h)//2
        return visit(l,m,depth+1)+visit(m,h,depth+1)
    cuts = sorted(set(range(FOLD.lo,LAST+1,scaled(".000005")))|{SWITCH.lo,SWITCH.hi,LAST})
    rows = []
    for i,(l,r) in enumerate(zip(cuts,cuts[1:])):
        rows.extend(visit(l,r))
        if i%5==4:
            print(i+1,len(rows),flush=True)
    contiguous(rows,"delta",FOLD.lo,LAST)
    return rows


def run(folder):
    family = Family(folder)
    files = [folder/"fold"/"loss.json",*[folder/(k+".json") for k in (
        "order","upper-join","shift","edge-shift","upper-shift")],*family.files]
    modules = (*SOURCES,"crossing_strip_fold_geometry")
    src = provenance(modules,files)
    data = verified(files[0])
    demand(data["passed"] and box(data["delta"]).lo==FOLD.lo,"loss coverage")
    earlier = prior(folder)
    rows = direct(family)
    final = []
    for row in data["cells"]:
        if box(row["delta"]).hi<=LAST:
            continue
        limits = tail(family,row)
        demand(min(x.lo for x in limits.values())>0,"tail "+str(pair(limits)))
        final.append(dict(delta=row["delta"],**pair(limits)))
    contiguous(final,"delta",LAST,box(data["delta"]).hi)
    found = [r for r in rows if r["delta"]==SWITCH.pair()]
    demand(len(found)==1 and found[0]["reason"]=="slope","crossing")
    demand(src["hashes"]==provenance(modules,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=["0.3985",data["delta"][1]],tip=data["tip"],
                previous=earlier,cells=rows,tail=final,switch=found[0],
                scope="d < d_fold only. theta_g^2 < C_P < theta_T^2 and C_P < C_Q. "
                      "C_Q - theta_T^2 changes from positive to negative exactly once. "
                      "The switch concerns a relative loss, not a phase boundary.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
