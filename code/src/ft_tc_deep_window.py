"""Recompute the Delta=0.40005 global heating path, starting at T=0.09."""
import argparse
from fractions import Fraction as F
from pathlib import Path

from ft_tc_bridge_thermal import alpha_range, box, cost, slabs
from ft_tc_deep_window_nodes import (D, DELTA, CENTER, WIDTH, N, DEGREE, LABELS, SIZES,
                                    EDGES, MODULES, encode, hot)
from ft_tc_enclosure import I, S, scaled, fmt
from ft_tc_global import P
from ft_tc_global_report import write
from ft_tc_low_window import heating, threshold
from ft_tc_open_trace import XMAX, demand
from ft_tc_rectangle import cheb_range, contiguous, derivative, transform
from ft_tc_scale_field import dot, point, provenance, power
from ft_tc_upper_bounds import circle, enclose, show, spectral_bounds, square, tail
from ft_tc_upper_join import verified

CUT = point(".00115")
G = box([".547643",".547733"])
X_SCHUR, X_END = point(".30"),point("1.60")
RHO, MF, MFIELD = F(4),10**9,10**24
FIELD_ERR = scaled("1e-12")
F_ERR = [scaled(v) for v in ("1e-22","1e-20","1e-18")]


def cold_bounds():
    """Normalized constant-path eigenprojection on the complex beta ellipse."""
    extent = enclose((RHO+1/RHO)/2)
    lo,hi = CENTER-extent*WIDTH,CENTER+extent*WIDTH
    demand(N==64 and lo.lo>0 and WIDTH.lo>S and 0<D.lo<=D.hi<scaled(".8"),"geometry")
    w,v = ((-lo*(point(".8")+D)/2).exp(),(-lo*D).exp())
    eta = point(".02")
    lam = 1-eta
    margin = eta*(lam-v)-w*w
    demand(margin.lo>0,"isolated eigenvalue")
    b = w/(lam-v)
    gap = (1-2*eta-v)/(1+eta)
    A = (1+2*w*w+v*v).sqrt()/lam
    demand(b.hi<S and gap.lo>0,"projector")
    j = 1/(lo*(point(".8")+D))
    z = hi*hi*(j+2*b*w+b*b*v*v)/(4*lam*lam*(1-b*b))
    def disk(r):
        arg = hi*r.sqrt()/2
        u = (arg.exp()+(-arg).exp())/2-1
        b2,d = 4*u/(lam*lam),2*u/lam
        light = (z*r).exp()
        W = 4*light+4*r+d*d/r
        C = square(light+r)*(light+A)+(light+2*r)*b2+d*b2
        Gbound = W*C+4*b2*square(d+r)
        return dict(R=r,W=W,shift=light+r,trace=2*Gbound,G=Gbound)
    small = disk(point(".04"))
    small["F"] = square(small["G"])/(16*square(small["R"])*gap*lo)
    R = point(".36")
    large = disk(R)
    large.update(H=square(large["G"])/(R*R*(R-X_SCHUR)),alpha=z/lo,
                 ring=square((3*z*X_END/2).exp())+
                 8*square((3*hi*X_END.sqrt()/4).exp())/power(lam,3))
    demand(X_SCHUR.hi<R.lo and X_END.hi<=XMAX*S and small["F"].hi<MF*S and
           max(y.hi for y in large.values())<MFIELD*S,"cold majorants")
    errors = {}
    for label,order,majorant,budget in [("field",0,MFIELD,FIELD_ERR)]+[
            (key,j,MF,F_ERR[j]) for j,key in enumerate(("F","F_beta","F_betabeta"))]:
        bound = enclose(tail(N,RHO,majorant,order))/power(WIDTH,order)
        demand(bound.hi<budget,"alias budget")
        errors[label] = dict(upper=fmt(bound.hi),budget=fmt(budget))
    limits = dict(beta_min=lo,beta_max=hi,w=w,v=v,eta=eta,margin_min=margin,
                  lam_min=lam,b=b,gap_min=gap,A=A,z=z)
    return dict(rho=str(RHO),N=N,degree=DEGREE,q="2",c="1",MF=MF,Mfield=MFIELD,
                domain=show(limits),small=show(small),large=show(large),errors=errors)


def hot_bounds():
    """The fixed Delta lies outside previously certified hot intervals."""
    demand((hot.T0,hot.T1)==EDGES[2:] and 0<F(hot.Q)<=F("1.35") and
           0<=F(hot.C)<=F(".65") and G.hi<=scaled(hot.G),"hot parameters")
    domain = spectral_bounds((1/F(hot.T1),1/F(hot.T0)),(F(DELTA),)*2,hot.RB,"beta",False)
    r,x = enclose(hot.RADIUS),enclose(hot.END)
    demand(0<x.lo<=x.hi<r.lo and x.hi<=XMAX*S,"hot field range")
    small,large = circle(domain,point(".04")),circle(domain,r)
    small["F"] = square(small["G"])/(square(2*point(hot.Q)*small["R"])*
                                     domain["gap_min"]*domain["beta_min"])
    large["det_over_x2"] = square(large["G"])/(r*(r-x))
    demand(small["F"].hi<hot.MF*S and
           max(large[k].hi for k in ("W","shift","trace","det_over_x2"))<hot.MFIELD*S,
           "hot majorants")
    errors = {}
    for key,m,budget in (("field",hot.MFIELD,hot.FIELD_ERR),("F",hot.MF,hot.F_ERR)):
        bound = enclose(tail(hot.NB,hot.RB,m))
        demand(bound.hi<scaled(budget),"hot budget")
        errors[key] = dict(upper=fmt(bound.hi),budget=budget)
    margin = 16*square(cost(G))*x
    demand(margin.lo>S,"hot field tail")
    return dict(rho=str(hot.RB),N=hot.NB,degree=hot.DEGREE,q=hot.Q,c=hot.C,
                domain=show(domain),small=show(small),large=show(large),errors=errors,
                x_end=hot.END,tail_ratio=margin.pair())


def fit(data):
    demand(len(data)==N and all(len(r)==sum(SIZES) for r in data),"cold shape")
    coeff = list(zip(*transform(data)))
    out,j = {},0
    for name,k in zip(LABELS,SIZES,strict=True):
        out[name] = coeff[j:j+k]
        j += k
    return out


def topology(f):
    first = [v/WIDTH for v in derivative(f)]
    second = [v/WIDTH for v in derivative(first)]
    def bound(poly,s,k):
        return dot(poly,cheb_range(s))+I(-F_ERR[k],F_ERR[k])
    ends = [bound(f,I(z),0) for z in (-S,S)]
    center = bound(f,point("-.6"),0)
    demand(min(q.lo for q in ends)>0 and center.hi<0,"quartic signs")
    rows = []
    def visit(l,r,mode,level):
        s = I(l,r)
        value = bound(second,s,2) if mode=="convex" else bound(first,s,1)
        if value.sign()==(-1 if mode=="falling" else 1):
            rows.append(dict(s=s.pair(),kind=mode,partial=value.pair()))
            return
        demand(level<18,"quartic derivative")
        m = (l+r)//2
        visit(l,m,mode,level+1)
        visit(m,r,mode,level+1)
    seams = [-S,scaled("-.7"),scaled("-.5"),S]
    for l,r,k in zip(seams[:-1],seams[1:],("falling","convex","rising"),strict=True):
        visit(l,r,k,0)
    contiguous(rows,"s",-S,S)
    return dict(ends=[z.pair() for z in ends],interior_s="-.6",interior=center.pair(),rows=rows)


def field_cover(polys,negative,cut):
    """Higher-order Schur remainder H; restore the actual negative x^2 term."""
    def visit(l,r,depth):
        x = I(l,r)
        if l>0:
            ring = polys["ring"].interval(x).lo-FIELD_ERR
            if ring>0:
                return [dict(x=x.pair(),ring=fmt(ring))]
        if r<=X_SCHUR.lo:
            z = {k:polys[k].interval(x).lo-FIELD_ERR for k in hot.LABELS}
            # Require H>0 even on the low-x part. If F>=0 this alone suffices.
            slack = (I(max(cut.lo,l))*I(z["det"])+negative).lo
            if min(z.values())>0 and (r<cut.lo or slack>0):
                item = dict(x=x.pair(),schur={k:fmt(v) for k,v in z.items()})
                if r>=cut.lo:
                    item["slack"] = fmt(slack)
                return [item]
        if depth==10:
            return None
        m = (l+r)//2
        left = visit(l,m,depth+1)
        if not left:
            return None
        right = visit(m,r,depth+1)
        return left+right if right else None
    cells = []
    points = (0,cut.lo,X_SCHUR.lo,X_END.lo)
    for l,r in zip(points[:-1],points[1:],strict=True):
        result = visit(l,r,0)
        if not result:
            return None
        cells += result
    return cells


def cover(data,cut=CUT):
    demand(0<cut.lo==cut.hi<X_SCHUR.lo,"invalid cut")
    def visit(l,r,depth):
        s = I(l,r)
        weights = cheb_range(s)
        a = dot(data["alpha"][0],weights).lo-FIELD_ERR
        beta = CENTER+WIDTH*s
        f = dot(data["a4"][0],weights).lo-F_ERR[0]
        deficit = 16*I(min(f,0))*I(beta.hi)
        if a>scaled(".2"):
            p = {k:P([dot(v,weights) for v in data[k]]) for k in (*hot.LABELS,"ring")}
            cells = field_cover(p,deficit,cut)
            if cells:
                return [dict(s=s.pair(),alpha=fmt(a),F=fmt(f),lower=fmt(deficit.lo),
                             fields=cells)]
        demand(depth<15,"unresolved field "+str(s.pair()))
        m = (l+r)//2
        return visit(l,m,depth+1)+visit(m,r,depth+1)
    return visit(-S,S,0)


def audit(rows,cut=CUT):
    contiguous(rows,"s",-S,S)
    slack,first = [],[]
    for row in rows:
        contiguous(row["fields"],"x",0,X_END.lo)
        b = CENTER+WIDTH*box(row["s"])
        penalty = 16*I(b.hi)*I(min(0,scaled(row["F"])))
        demand(scaled(row["lower"])==penalty.lo and scaled(row["alpha"])>S//5 and
               (16*square(point(row["alpha"]))*X_END).lo>S,"cold constants")
        for cell in row["fields"]:
            x = box(cell["x"])
            demand(("ring" in cell)!=("schur" in cell),"ambiguous field test")
            if "ring" in cell:
                demand(x.lo>0 and scaled(cell["ring"])>0,"ring test")
                continue
            p = cell["schur"]
            demand(x.hi<=X_SCHUR.hi and min(scaled(p[k]) for k in hot.LABELS)>0,
                   "Schur positivity")
            if x.lo==0:
                first.append(scaled(p["det"]))
            if x.hi>=cut.lo:
                y = (I(max(cut.lo,x.lo))*point(p["det"])+penalty).lo
                demand(y==scaled(cell["slack"]) and y>0,"negative quartic")
                slack.append(y)
    demand(slack and len(first)==len(rows),"origin or distal check")
    return dict(H_first_min=fmt(min(first)),slack_min=fmt(min(slack)),
                beta_cells=len(rows),field_cells=sum(len(v["fields"]) for v in rows))


def exit_box(g):
    """Bracket the unique hot crossing for a fixed g."""
    l,r = map(scaled,EDGES[2:])
    def compare(i):
        return (alpha_range(I(i),D)-cost(g)).sign()
    demand(compare(l)==1 and compare(r)==-1,"hot entry signs")
    while r-l>scaled("1e-20"):
        m = (l+r)//2
        y = compare(m)
        demand(y,"unresolved hot bracket")
        if y>0:
            l = m
        else:
            r = m
    return I(l,r)


def thermal():
    ends = [alpha_range(point(t),D)-cost(G) for t in EDGES]
    demand([m.sign() for m in ends]==[-1,1,1,-1],"local margin signs")
    demand(0<G.lo and (2*G*G).hi<scaled(EDGES[-1]),"infinite hot tail")
    strips = {mode:slabs(scaled(lo),scaled(hi),D,G,mode) for mode,lo,hi in
              zip(("cold","middle","hot"),EDGES[:-1],EDGES[1:],strict=True)}
    exits = [exit_box(I(g)) for g in (G.lo,G.hi)]
    demand(exits[0].hi<exits[1].lo,"hot exit ordering")
    return dict(T=list(EDGES),m=[z.pair() for z in ends],strips=strips,
                positive_min={k:fmt(min(scaled(r["positive"][0]) for r in rows))
                              for k,rows in strips.items()},tail_start=(2*G*G).pair(),
                exit_at_g_edges=[z.pair() for z in exits])


def thresholds():
    low,f1 = threshold(D,[".094536827100",".094536827101"],1)
    high,f2 = threshold(D,[".139788789201",".139788789202"],-1)
    gl,gr = [1/(4*alpha_range(t,D).sqrt()) for t in (high,low)]
    demand(scaled(EDGES[0])<low.lo<low.hi<high.lo<high.hi<scaled(EDGES[1]) and
           G.lo<gl.lo<gl.hi<gr.lo<gr.hi<G.hi,"critical temperatures or couplings")
    return dict(delta=DELTA,cut=fmt(CUT.lo),g=G.pair(),T_minus=low.pair(),T_plus=high.pair(),
                F_brackets=[f1,f2],g_lower=gl.pair(),g_upper=gr.pair(),width=(gr-gl).pair())


def run(path):
    src = provenance((*MODULES,"deep_window"),[path])
    data = verified(path)
    demand(data["hashes"]==provenance(MODULES)["hashes"] and
           (data["N"],data["scale"],data["degree"],data["delta"])==(N,S,DEGREE,DELTA) and
           data["cold_edges"]+data["hot_edges"]==list(EDGES) and
           data["labels"]==list(LABELS) and data["sizes"]==list(SIZES),"nodes mismatch")
    cold,hot_limits = cold_bounds(),hot_bounds()
    indices = (0,N-1,N,N+hot.NB-1)
    for i in indices:
        demand(encode(i)==(data["cold"]+data["hot"])[i],"endpoint replay")
    def grid(name):
        return [[I(*y) for y in row] for row in data[name]]
    coeff = fit(grid("cold"))
    signs = topology(coeff["a4"][0])
    rows = cover(coeff)
    summary = audit(rows)
    section = dict(**thresholds(),plan=thermal(),topology=signs,coverage=rows,
                   summary=summary,hot=heating(grid("hot")))
    demand(src["hashes"]==provenance((*MODULES,"deep_window"),[path])["hashes"],"source drift")
    return dict(**src,sections=[section],cold_bounds=cold,hot_bounds=hot_limits,
                replay_indices=list(indices),passed=True,
                scope="Delta=0.40005, T>=0.09. The cold all-field result for F>=0 and "
                      "x>=cut exclusion for F<0 assume alpha<=c_g. For F<0 the smaller "
                      "fields require the separate arc certificate. Hot exit fully checked.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    opt = parser.parse_args()
    if opt.output.exists():
        raise FileExistsError(opt.output)
    result = run(opt.input.resolve())
    z = result["sections"][0]
    print(z["summary"],"hot bands",len(z["hot"]["cells"]),flush=True)
    write(opt.output,result)
