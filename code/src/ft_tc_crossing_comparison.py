"""Comparison of the two curvatures in equilibrium scalar free energies.

The modified offset is a new calculation using the form of Shu He's
four-level model, not a result quoted from He. All comparison results
correspond to equilibrium in the thermodynamic limit.
"""
import argparse
from pathlib import Path

from ft_tc_crossing_fredholm import (I, S, ONE, ZERO, pt, mid, power, exp, fmt, scaled,
                                      lower, upper, demand)
from ft_tc_global_report import write
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified

CODE = ("crossing_comparison","crossing_fredholm","crossing_moments","deep_trace",
        "enclosure","open_trace","scale_field","global_report","upper_join")
OM, GAP, B = pt("1.46"), pt(".17"), pt(".8")


def box(pair):
    return I(pt(pair[0]).lo,pt(pair[1]).hi)


def fields(t,d):
    """Zero-field cumulants, with independently differentiated weights."""
    b2 = B*B
    energies = [ZERO,OM,d,d+GAP]
    offsets = [ZERO,ZERO,ONE,ONE]
    rates = [exp(-v/t) for v in energies]
    norm = sum(rates)
    w = [p/norm for p in rates]
    a = [j*b2/g for g in (OM,GAP) for j in (-1,1)]
    u = [-2*j*b2*b2/power(g,3) for g in (OM,GAP) for j in (-1,1)]
    v = [12*j*power(b2,3)/power(g,5) for g in (OM,GAP) for j in (-1,1)]
    def ev(*args):
        ans = ZERO
        for i in range(4):
            y = w[i]
            for q in args: y *= q[i]
            ans += y
        return ans
    def ctr(q):
        m = ev(q)
        return [p-m for p in q]
    ac,ec,hc = map(ctr,(a,energies,offsets))
    alpha = -ev(a)
    at = -ev(ac,ec)/power(t,2)
    att = -ev(ac,ec,ec)/power(t,4)-2*at/t
    atd = ev(ac,ec,hc)/power(t,3)-ev(ac,hc)/power(t,2)
    f = (ev(u)-ev(ac,ac)/t)/2
    ft = (ev(u,ec)/power(t,2)-ev(ac,ac,ec)/power(t,3)+ev(ac,ac)/power(t,2))/2
    fd = (-ev(u,hc)/t+ev(ac,ac,hc)/power(t,2))/2
    c = (ev(v)-3*ev(ac,u)/t+ev(ac,ac,ac)/power(t,2))/6
    return dict(alpha=alpha,F=f,C=c,at=at,att=att,atd=atd,ft=ft,fd=fd)


def contract(t,d):
    tc,dc = mid(t),mid(d)
    u = fields(tc,dc)
    v = fields(t,d)
    a,b,c,e = [u[k] for k in ("ft","fd","att","atd")]
    det = a*e-b*c
    inv = [[mid(r/det) for r in row] for row in ((e,-b),(-c,a))]
    demand((inv[0][0]*inv[1][1]-inv[0][1]*inv[1][0]).sign(),"Jacobian")
    center = [tc,dc]
    image = []
    q = 0
    for i,(r,s) in enumerate(inv):
        w = (1-i-r*v["ft"]-s*v["att"],i-r*v["fd"]-s*v["atd"])
        y = center[i]-r*u["F"]-s*u["at"]+w[0]*(t-tc)+w[1]*(d-dc)
        image.append(y)
        q = max(q,sum(z.mag() for z in w))
    demand(q<S and all(c.lo<y.lo<=y.hi<c.hi for c,y in zip((t,d),image)),"contraction")
    return (*image,dict(input=[v.pair() for v in (t,d)],q=fmt(q),
                        image=[v.pair() for v in image]))


def common():
    rad = I(-scaled(".00000002"),scaled(".00000002"))
    t,d = pt(".03913306")+rad,pt(".00707433")+rad
    history = []
    for _ in range(4):
        t,d,info = contract(t,d)
        history.append(info)
    v = fields(t,d)
    demand(not v["F"].sign() and not v["at"].sign(), "common root")
    demand(v["C"].lo>0 and v["ft"].lo>0 and v["att"].hi<0,"orientation")
    ap = v["atd"]-v["att"]*v["fd"]/v["ft"]
    ratio = B*B/(2*t*v["alpha"])
    demand(ap.sign() and ratio.hi<5*S,"global and transverse")
    v.update(T=t,D=d,coupling=1/(2*v["alpha"].sqrt()),A_D=ap,tail_ratio=ratio)
    return v,history


def geometry(a,t,c,ft,bn):
    b = ft/(2*c)
    bs = bn-ft*b
    spin = bn-2*ft*ft/(3*c)
    demand(a.lo>0 and t.lo>0 and c.lo>0 and ft.lo>0 and bn.lo>0 and
           bs.sign() and spin.sign(),"regular curvatures")
    return dict(alpha=a,T=t,C=c,F_T=ft,B_cont=bn,B_first=bs,B_spin=spin,
                index=ft*b/bn,heat_quadratic=t*bs/(a*a*b))


def spin_one():
    # Ordered generalized Blume-Capel. J=1 at the common point.
    t, d = ONE/3, ONE/2
    r = exp(pt("1.5"))/4
    q = ONE/3
    qp = q*(1-q)*d/(t*t)
    qpp = qp*((1-2*q)*d/(t*t)-2/t)
    a = q/(2*t)
    att = qpp/(2*t)-qp/(t*t)+q/power(t,3)
    ft = qp*(6*q-1)/(24*power(t,3))
    c = -q*(1-15*q+30*q*q)/(720*power(t,5))
    out = geometry(a,t,c,ft,-att)
    out.update(r=r,D=d)
    return out


def run(fold_file,he_file):
    paths = [fold_file,he_file]
    fold = verified(fold_file)
    z = {k:box(v) for k,v in fold["constants"].items()}
    chain = geometry(z["alpha"],box(fold["T"]),z["a6"],z["F_T"],z["B_cont"])
    spin = spin_one()
    four,history = common()
    calc = geometry(four["alpha"],four["T"],four["C"],four["ft"],-four["att"])
    demand(chain["B_first"].lo>0 and chain["B_spin"].hi<0 and
           spin["B_first"].hi<0 and calc["B_first"].hi<0,"comparison")
    original = fields(pt(".093257391514"),pt(".30"))
    demand(original["at"].lo>0 and four["D"].hi<pt(".008").lo,"different source example")
    convert = lambda x:{k:u.pair() for k,u in x.items()}
    info = dict(chain=convert(chain),spin_one=convert(spin),
                four=convert({**four,**calc}),contraction=history,
                original_alpha_T=original["at"].pair())
    return dict(**provenance(CODE,paths),passed=True,**info,
                conventions="J=-0.2 for chain. Spin one: J=1 at reference. Four levels: omega=1.",
                scope="New calculations. No priority claim for a special tangency alone.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fold",type=Path,required=True)
    p.add_argument("--he",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    out = run(args.fold.resolve(),args.he.resolve())
    for k in ("chain","spin_one","four"):
        print(k, {u:float(v[0]) for u,v in out[k].items() if
                  u in ("D","T","A_D","B_cont","B_first","B_spin","index","heat_quadratic")})
    write(args.output,out)
