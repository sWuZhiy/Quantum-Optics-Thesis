"""Local certificates for three genuine thermal transitions in each comparator.

Each candidate is solved in T alone (continuous), or in (T,x) at
coexistence. Convexity of a normalized trace difference controls ALL x.
No claim of completeness away from the reported neighborhoods.
"""
import argparse
from pathlib import Path

from ft_tc_crossing_comparison import (
    CODE, OM, GAP, B, ONE, ZERO, I, S, pt, mid, scaled, power, exp, fmt, demand,
    fields, box, verified, provenance, write
)


def ground(t,model,d):
    if model=="four":
        return fields(t,d)
    # D=1/2, d is the degeneracy.
    e = 2*d*exp(-ONE/(2*t))
    q = e/(1+e)
    qt = q*(1-q)/(2*t*t)
    return dict(alpha=q/(2*t),F=q*(3*q-1)/(24*power(t,3)),
                at=(qt-q/t)/(2*t),ft=(6*q-1)*qt/(24*power(t,3))
                -q*(3*q-1)/(8*power(t,4)))


def energies(model,d,x):
    """Energy, dE/dx, d2E/dx2 and multiplier. x>0 for spin one."""
    if model=="one":
        y = x.sqrt()
        yield ZERO,ZERO,ZERO,ONE
        for s in (-1,1):
            yield ONE/2+s*y,s/(2*y),-s/(4*power(y,3)),d
    else:
        for g,offset in ((OM,ZERO),(GAP,d)):
            y = (g*g/4+B*B*x).sqrt()
            for s in (-1,1):
                yield offset+g/2+s*y,s*B*B/(2*y),-s*power(B,4)/(4*power(y,3)),ONE


def jets(t,x,m,model,d):
    """Unnormalized K and its derivatives Kx, KT, Kxx and KxT."""
    if model=="one":
        z = 2*d*exp(-ONE/(2*t))
        zt = z/(2*t*t)
        z += ONE
    else:
        e = [ZERO,OM,d,d+GAP]
        u = [exp(-v/t) for v in e]
        z,zt = sum(u),sum(a*b for a,b in zip(e,u))/(t*t)
    weight = exp(m*x/t)
    c = z*weight
    cx = c*m/t
    ct = zt*weight-c*m*x/(t*t)
    cxx = cx*m/t
    cxt = (ct-c/t)*m/t
    for e,p,q,r in energies(model,d,x):
        w = r*exp(-e/t)
        c -= w
        cx += w*p/t
        ct -= w*e/(t*t)
        cxx -= w*(p*p/t-q)/t
        cxt += w*p*(e/t-1)/(t*t)
    return (c,cx),(ct,cx,cxt,cxx),z*weight


def inverse(jac):
    p,q,r,s = jac
    det = p*s-q*r
    a,b,c,e = [mid(v/det) for v in (s,-q,-r,p)]
    demand((a*e-b*c).sign(),"preconditioner")
    return a,b,c,e


def finite(t,x,m,model,d):
    def step(t,x):
        (u,v),jac,_ = jets(t,x,m,model,d)
        a,b,c,e = inverse(jac)
        return mid(t-a*u-b*v),mid(x-c*u-e*v)
    for _ in range(12):
        t,x = step(t,x)
        demand(x.lo>0,"positive saddle")
    rad = I(-scaled("1e-25"),scaled("1e-25"))
    tb,xb = t+rad,x+rad
    (u,v),jc,_ = jets(t,x,m,model,d)
    a,b,c,e = inverse(jc)
    _,(p,q,r,s),den = jets(tb,xb,m,model,d)
    j1,j2 = 1-a*p-b*r,-a*q-b*s
    j3,j4 = -c*p-e*r,1-c*q-e*s
    rho = max(j1.mag()+j2.mag(),j3.mag()+j4.mag())
    rt = t-a*u-b*v+j1*rad+j2*rad
    rx = x-c*u-e*v+j3*rad+j4*rad
    demand(rho<S and tb.lo<rt.lo<=rt.hi<tb.hi and xb.lo<rx.lo<=rx.hi<xb.hi,"contraction")
    heat = -tb*tb*p/den
    demand(s.lo>0 and heat.sign() and xb.lo>0,"simple coexistence")
    return tb,xb,heat,dict(image=[rt.pair(),rx.pair()],q=fmt(rho))


def continuous(t,m,model,d):
    for _ in range(12):
        f = ground(t,model,d)
        t = mid(t+(m-f["alpha"])/f["at"])
    rad = I(-scaled("1e-25"),scaled("1e-25"))
    tb = t+rad
    f = ground(tb,model,d)
    a,b = [ground(I(i),model,d)["alpha"]-m for i in (tb.lo,tb.hi)]
    demand(a.sign()*b.sign()==-1 and f["at"].sign()==b.sign()
           and f["F"].lo>0,"simple continuous root")
    return tb,ZERO,ZERO,dict(alpha_T=f["at"].pair(),F=f["F"].pair())


def section(model,d,m,seeds):
    row = []
    for t,x in seeds:
        if x.lo>0:
            t,x,h,ticket = finite(t,x,m,model,d)
            sign = h.sign()
        else:
            t,x,h,ticket = continuous(t,m,model,d)
            sign = box(ticket["alpha_T"]).sign()
        f = ground(t,model,d)
        b2 = B*B if model=="four" else ONE
        tail = b2/(2*m*t)
        # p3 = [x^3] Z/Z0 by taking the log series in reverse.
        if model=="four":
            p3 = -f["C"]/t-f["alpha"]*f["F"]/(t*t)+power(f["alpha"]/t,3)/6
        else:
            p3 = f["alpha"]/(360*power(t,5))
        c3 = power(m/t,3)/6-p3
        demand(c3.lo>0 and tail.hi<7*S,"positive series tail")
        row.append(dict(T=t.pair(),x=x.pair(),Q=h.pair(),orientation=sign,
                        c3=c3.pair(),tail=tail.pair(),**ticket))
    demand([u["orientation"] for u in row]==[-1,1,-1],"phase sequence")
    demand(all(box(a["T"]).hi<box(b["T"]).lo for a,b in zip(row,row[1:])),"root order")
    return dict(m=m.pair(),points=row)


def prove(model,d,t,base):
    for _ in range(8):
        f = ground(t,model,d)
        t = mid(t-f["F"]/f["ft"])
    f = ground(t,model,d)
    a,slope = f["alpha"],f["at"]
    b1,b0 = [-mid(box(base["B_first"])),mid(box(base["B_cont"]))]
    b = mid(box(base["F_T"])/(2*box(base["C"])))
    demand(slope.lo>0 and b1.lo>0,"case")
    out = []
    for mu in (-power(slope,2)/(4*b1),power(slope,2)/(4*b0)):
        m = mid(a+mu)
        u1 = (slope*slope+2*b1*mu).sqrt()
        u2 = (slope*slope-2*b0*mu).sqrt()
        left = [(-slope-u1)/b1,(-slope+u1)/b1]
        right = [(slope-u2)/b0,(slope+u2)/b0]
        seeds = [(mid(t+u),mid(-b*u)) for u in left if u.hi<0]
        seeds.extend((mid(t+u),ZERO) for u in right if u.lo>0)
        out.append(section(model,d,m,seeds))
    return dict(input=d.pair(),sections=out)


def run(path):
    data = verified(path)
    r = prove("one",pt("1.13"),pt(".33"),data["spin_one"])
    q = prove("four",pt(".0072"),pt(".039"),data["four"])
    return dict(**provenance((*CODE,"crossing_triple"),[path]),passed=True,
                one=r,four=q,scope="At least three simple global onsets. No remote root count.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--curves",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    out = run(args.curves.resolve())
    for model in ("one","four"):
        for part in out[model]["sections"]:
            print(model,float(part["m"][0]),[[float(p[k][0]) for k in
                  ("T","x","Q")] for p in part["points"]])
    write(args.output,out)
