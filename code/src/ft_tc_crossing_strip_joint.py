"""Transport minimax relative-retention points through finite-width d cells."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_joint_tip import (SOURCES, Family, FoldStrip, FoldSlope, Signed,
    FOLD, ZERO, ONE, I, S, scaled, fmt, point, box, pair, partials, peak, LAST,
    intersect, power, verified, provenance, write, contiguous, demand, entropy, S_delta)
from ft_tc_crossing_strip_low_shift import (LowStrip, LowSlope, LOW, bracket as low,
    CODE as C0)
from ft_tc_crossing_strip_shift import (Strip, DeltaSlope, DOMAIN, bracket as main,
    CODE as C1, station, envelope)
from ft_tc_crossing_strip_edge_shift import (EdgeStrip, EdgeSlope, EDGE, bracket as edge,
    CODE as C2)
from ft_tc_crossing_strip_upper_shift import (UpperStrip, UpperSlope, UPPER, bracket as high,
    CODE as C3)
from ft_tc_scale_field import pm
from ft_tc_scale_series import mid, root

MODULES = tuple(dict.fromkeys((*SOURCES,*C0,*C1,*C2,*C3,"crossing_strip_joint",
                                "crossing_strip_joint_tip")))
STAGES = (
    (LOW,LowStrip,LowSlope,low,"low-shift",20),
    (DOMAIN,Strip,DeltaSlope,main,"shift",40),
    (EDGE,EdgeStrip,EdgeSlope,edge,"edge-shift",30),
    (UPPER,UpperStrip,UpperSlope,high,"upper-shift",20),
    (I(FOLD.lo,LAST),FoldStrip,FoldSlope,None,"fold/loss",40),
)


def surface(family,d,i):
    a,f,h,_,_,_ = STAGES[i]
    demand(a.lo<=d.lo<=d.hi<=a.hi,"model domain")
    c,w = f(family,d),h(family,d)
    return (Signed(c),Signed(w)) if i==4 else (c,w)


def at_joint(c,w,span,s):
    h = lambda t:entropy(c.arc(t))-s
    slope = lambda t:c.arc(t)["St"]
    demand(h(I(span.lo)).hi<0<h(I(span.hi)).lo,"balance bracket")
    for _ in range(6):
        if span.hi-span.lo<scaled(".0008"):
            break
        m = mid(span)
        side = h(m).sign()
        if not side:
            break
        span = I(m.lo,span.hi) if side<0 else I(span.lo,m.hi)
    t = root(span,h,slope)
    j = partials(c,w,t)
    demand(not (entropy(j)-s).sign() and j["St"].lo>0 and j["Pt"].hi<0<j["Qt"].lo,
           "positive balance")
    return j


def point_values(family,d,i):
    c,w = surface(family,d,i)
    f = STAGES[i][3]
    p,q = [station(c,w,k,f(d,k)) if f else peak(c,w,k) for k in ("P","Q")]
    s = q["Q"]/p["P"]
    j = at_joint(c,w,I(p["T"].hi,q["T"].lo),s)
    h = intersect(j["P"]/p["P"],j["Q"]/q["Q"])
    cp,cq,cj = 1-q["P"]/p["P"],1-p["Q"]/q["Q"],1-h
    T = 2*j["T"]-p["T"]-q["T"]
    G = p["g"]+q["g"]-2*j["g"]
    return dict(T_P=p["T"],T_Q=q["T"],T_joint=j["T"],g_joint=j["g"],
                P_max=p["P"],Q_max=q["Q"],P_joint=j["P"],Q_joint=j["Q"],S_joint=s,
                C_P=cp,C_Q=cq,C_joint=cj,relative=h,
                T_excess=T,g_excess=G,P_excess=4*cj-cp,Q_deficit=cq-4*cj)


def motion(z,dt):
    return -8*power(z["g"],3)*(z["M_d"]+dt*z["Mt"])


def derivative(key,z,other,loss):
    change = other[key+"_d"]+other[key+"t"]*other["dT"]
    return (z[key+"_d"]*(1-loss)-change)/z[key]


def transported(family,d,i,anchor,old):
    if not d.hi>d.lo:
        return anchor
    c,w = surface(family,d,i)
    u = d-mid(d)
    def refine(key):
        t = anchor["T_"+key]+u*box(old["T_"+key])
        for _ in range(2):
            y = partials(c,w,t)
            demand(y[key+"tt"].hi<0,"peak width")
            dt = intersect(-y[key+"_Td"]/y[key+"tt"],box(old["T_"+key]))
            y["dT"] = dt
            t = intersect(t,anchor["T_"+key]+u*dt)
        y["dg"] = motion(y,dt)
        y[key] = intersect(y[key],anchor[key+"_max"]+u*y[key+"_d"])
        return y
    p,q = refine("P"),refine("Q")
    s = q["Q"]/p["P"]
    for _ in range(4):
        sd = (q["Q_d"]-s*p["P_d"])/p["P"]
        s = intersect(s,anchor["S_joint"]+u*sd)
    k = (8,8,16,20,40)[i]
    pad = point(".000001")+I(u.mag())*k
    span = intersect(anchor["T_joint"]+pm(pad),I(p["T"].hi,q["T"].lo))
    j = at_joint(c,w,span,s)
    tj = (sd-S_delta(j))/j["St"]
    gj = motion(j,tj)
    cp,cq = 1-q["P"]/p["P"],1-p["Q"]/q["Q"]
    cj = 1-intersect(j["P"]/p["P"],j["Q"]/q["Q"])
    for _ in range(5):
        dp = derivative("P",p,q,cp)
        dq = derivative("Q",q,p,cq)
        dj = (p["P_d"]*(1-cj)-j["P_d"]-j["Pt"]*tj)/p["P"]
        cp = intersect(cp,anchor["C_P"]+u*dp)
        cq = intersect(cq,anchor["C_Q"]+u*dq)
        cj = intersect(cj,anchor["C_joint"]+u*dj)
    v = dict(T_joint=tj,g_joint=gj,C_joint=dj,C_P=dp,C_Q=dq,
             T_excess=2*tj-p["dT"]-q["dT"],g_excess=p["dg"]+q["dg"]-2*gj,
             P_excess=4*dj-dp,Q_deficit=dq-4*dj)
    bounds = {k:anchor[k]+u*x for k,x in v.items()}
    return v,bounds


def issues(v,b):
    return ([k for k in ("T_excess","g_excess","P_excess","Q_deficit","C_joint") if b[k].lo<=0]+
            [k for k in ("T_joint","C_joint") if v[k].hi>=0]+
            (["g_joint"] if v["g_joint"].lo<=0 else []))


def cells(family,i,slopes):
    span,_,_,_,_,n = STAGES[i]
    def visit(left,right,depth=0):
        d = I(left,right)
        z = point_values(family,mid(d),i)
        try:
            v,b = transported(family,d,i,z,slopes)
            ok = not issues(v,b)
        except ArithmeticError:
            if depth>=8:
                raise
            ok = False
        if ok:
            return [dict(delta=d.pair(),center=pair(z),bounds=pair(b),derivatives=pair(v))]
        demand(depth<8,"subdivision "+str(d.pair()))
        m = (left+right)//2
        return visit(left,m,depth+1)+visit(m,right,depth+1)
    cuts = [span.lo+(span.hi-span.lo)*j//n for j in range(n+1)]
    rows = []
    for a,b in zip(cuts,cuts[1:]):
        rows.extend(visit(a,b))
    contiguous(rows,"delta",span.lo,span.hi)
    demand(all(not issues(*({k:box(y) for k,y in x[h].items()}
                 for h in ("derivatives","bounds"))) for x in rows),"row audit")
    return dict(delta=span.pair(),cells=rows,derivatives=envelope(rows))


def run(folder):
    family = Family(folder)
    files = [folder/(z[-2]+".json") for z in STAGES]+[
        folder/"fold"/(z+".json") for z in ("joint-tip","peaks","geometry")]+family.files
    src = provenance(MODULES,files)
    blocks = []
    for i,part in enumerate(STAGES):
        known = verified(files[i])
        demand(known["passed"] and known["delta"][0]==fmt(part[0].lo) and
               box(known["delta"]).hi>=part[0].hi,"d coverage")
        v = cells(family,i,known["derivatives"])
        print(i,len(v["cells"]),flush=True)
        blocks.append(v)
    contiguous(blocks,"delta",LOW.lo,LAST)
    tip,peaks,geometry = map(verified,files[5:8])
    demand(tip["passed"] and peaks["passed"] and geometry["passed"] and
           box(tip["delta"]).lo==LAST and tip["tip"]==peaks["tip"]["bounds"] and
           box(tip["delta"]).hi==box(tip["tip"]["d"]).hi,"tail seam")
    for v in tip["cells"]:
        x = v["bounds"]
        demand(max(box(x[k]).hi for k in ("T_d","C_d"))<0 and
               min(box(x[k]).lo for k in ("eta_T_excess","eta_g_excess",
                   "P_excess","Q_deficit"))>0,"tail")
    contiguous(tip["cells"],"delta",LAST,box(tip["delta"]).hi)
    for z in peaks["cells"]:
        if box(z["F"]).lo<=0:
            demand(box(z["M_d"]).hi<0<box(z["Mt"]).lo,"g increases")
    demand(src["hashes"]==provenance(MODULES,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=[fmt(LOW.lo),tip["delta"][1]],tip=tip["tip"],
                covered=blocks,tail=tip["delta"],limits=tip["limits"],
                scope="Combined with the global field and temperature checks. For d below "
                    "the open fold: C_P/4 < C_joint < C_Q/4. In temperature and coupling "
                    "the balanced point is strictly past the midpoint towards Q. Its T and "
                    "relative loss both decrease, and its coupling increases.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
