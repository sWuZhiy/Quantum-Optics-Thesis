"""Constrained optical and thermal maxima at fixed relative retention."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_joint import (STAGES, Family, LOW, FoldStrip, FoldSlope,
    Signed, surface, S, I, point, box, fmt, scaled, demand, pair, partials, provenance,
    verified, write, contiguous, envelope)
from ft_tc_crossing_strip_front import CODE, APERTURES
from ft_tc_crossing_strip_joint_tip import hull

MODULES = (*CODE,"crossing_strip_jacobian")


def scalar(x):
    return I(max(0,x.lo),max(0,x.hi))


def transport(y,p,q):
    u,v = scalar(-y["Pt"]),scalar(y["Qt"])
    return (-y["P_d"])*v-u*(y["Q_d"]-q),(-y["Q_d"])*u-v*(y["P_d"]-p)


def cells(family,i,d,t,j,p,q):
    c,w = surface(family,d,i)
    a,b = t.lo,t.hi
    ticks = [*range(a,b,scaled(".00065")),b]
    def visit(l,h,depth=0):
        z = I(l,h)
        y = partials(c,w,z)
        B,A = transport(y,p,q)
        active = {}
        if l<=j.hi:
            active["optical"] = B
        if h>=j.lo:
            active["thermal"] = A
        if all(v.lo>0 for v in active.values()):
            return [dict(T=z.pair(),**{k:fmt(v.lo) for k,v in active.items()})]
        if depth>=3:
            return []
        m = (l+h)//2
        u,v = visit(l,m,depth+1),visit(m,h,depth+1)
        return u+v if u and v else []
    out = []
    for l,h in zip(ticks,ticks[1:]):
        rows = visit(l,h)
        if not rows:
            return None
        out += rows
    contiguous(out,"T",a,b)
    return out


def overlaps(a,b):
    return max(a.lo,b.lo)<min(a.hi,b.hi)


def cover(family,block,record,i):
    def visit(group):
        d = hull([box(z["delta"]) for z in group])
        j = hull([box(z["bounds"]["T_joint"]) for z in group])
        p0,q0 = [hull([box(z["center"][k]) for z in group]) for k in ("T_P","T_Q")]
        size = I(max(box(z["delta"]).hi-box(z["delta"]).lo for z in group)+2)/2
        rates = [z["derivatives"] for z in record["cells"] if overlaps(d,box(z["delta"]))]
        p,q,dt,dq = [hull([box(y[k]) for y in rates]) for k in
                      ("peak_P","peak_Q","T_P","T_Q")]
        a,b = p0-I(dt.mag())*size,q0+I(dq.mag())*size
        t = I(max(a.lo,APERTURES[i].lo),min(b.hi,APERTURES[i].hi))
        detail = cells(family,i,d,t,j,p,q)
        if detail:
            return [dict(delta=d.pair(),T=t.pair(),joint=j.pair(),dp=p.pair(),dq=q.pair(),
                         cells=detail)]
        n = len(group)//2
        demand(n>0,"failed cell "+str(d.pair()))
        return visit(group[:n])+visit(group[n:])
    rows = visit(block["cells"])
    h = box(block["delta"])
    contiguous(rows,"delta",h.lo,h.hi)
    return rows


def last(family,tail):
    out = []
    for r in tail["cells"]:
        d = box(r["delta"])
        c,w = Signed(FoldStrip(family,d)),Signed(FoldSlope(family,d))
        t = box([".1254",".1266"])
        demand(c.arc(t)["Ptt"].hi<0 and c.arc(I(t.lo))["Pt"].lo>0>c.arc(I(t.hi))["Qt"].hi,
               "terminal window")
        vals = []
        for a in range(t.lo,t.hi,scaled(".0001")):
            y = partials(c,w,I(a,min(t.hi,a+scaled(".0001"))))
            vals.append(dict(K=-y["Ptt"],H=-y["Qtt"],p=-y["P_d"],q=-y["Q_d"]))
        K,H,p,q = [hull([z[k] for z in vals]) for k in ("K","H","p","q")]
        e = box(r["bounds"]["eta_T"])
        B = p*H*(1-e)-K*e*I(q.hi-q.lo)
        A = q*K*e-H*(1-e)*I(p.hi-p.lo)
        demand(min(z.lo for z in (K,H,p,q,e,1-e,B,A))>0,"last sign")
        out.append(dict(delta=r["delta"],T=t.pair(),**pair(dict(e=e,K=K,H=H,p=p,q=q,
                        optical_scaled=B,thermal_scaled=A))))
    return out


def run(folder):
    family = Family(folder)
    files = [folder/(k+".json") for k in ("joint","front","fold/joint-tip")]+[
        folder/(s[4]+".json") for s in STAGES]+family.files
    src = provenance(MODULES,files)
    j,f,t = map(verified,files[:3])
    demand(j["passed"] and f["passed"] and t["passed"] and j["tip"]==f["tip"]==t["tip"],
           "Pareto evidence")
    end = last(family,t)
    rows = []
    for i,part in enumerate(j["covered"]):
        r = verified(files[3+i])
        a = box(part["delta"])
        demand(r["passed"] and box(r["delta"]).lo<=a.lo<a.hi<=box(r["delta"]).hi,"prior")
        contiguous(r["cells"],"delta",*map(scaled,r["delta"]))
        rows += cover(family,part,r,i)
        print(i,len(rows),flush=True)
    contiguous(rows+end,"delta",LOW.lo,box(t["tip"]["d"]).hi)
    demand(src["hashes"]==provenance(MODULES,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=j["delta"],tip=t["tip"],groups=rows,tail=end,
                scope="For any required common retention r below one, the largest absolute "
                  "P and the largest absolute Q among feasible settings both decrease "
                  "strictly as d increases through the feasible part of the strip.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
