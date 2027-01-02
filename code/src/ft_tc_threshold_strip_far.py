"""Outer pressure via five-site thermal trace, with a bilinear price support."""
from ft_tc_descent_far import (CODE as ORIGIN, SPEC, N, DEG, DEPTH, END, I, ONE, S,
    point, box, base, budget, transfer, weights, local_range, taylor_exp,
    provenance, fmt, contiguous, demand, argparse, Path, write)

CODE = (*ORIGIN,"threshold_strip_far")
START = point(".1")
LABELS = ("0.37","0.3725","0.375","0.3775","0.38")
# Millionths of R at the anchors. Interpolation is linear in beta and delta.
LEVELS = (("4.5", (0,0,0,0,0)),
          ("5",   (0,0,0,0,0)),
          ("5.25",(2,0,0,0,0)),
          ("5.5", (19,6,0,0,0)),
          ("5.75",(31,18,6,0,0)),
          ("6",   (39,26,14,1,0)),
          ("6.25",(45,32,20,7,0)),
          ("6.5", (49,36,24,11,0)),
          ("7",   (53,41,29,16,3)),
          ("7.5", (54,42,30,18,6)),
          ("12",  (54,42,30,18,6)))


def price(i,beta):
    for (l,vl),(r,vr) in zip(LEVELS,LEVELS[1:]):
        if point(l).lo<=beta.lo<=beta.hi<=point(r).hi:
            z=(beta-point(l))/(point(r)-point(l))
            return vl[i]+(vr[i]-vl[i])*z
    raise ArithmeticError("price node")


def support(d,b):
    """Upper bound on beta*L; beta*L is affine in d and increases in beta."""
    labels = list(map(point,LABELS))
    i, = [k for k in range(len(labels)-1) if labels[k].lo<=d.lo and d.hi<=labels[k+1].hi]
    t = (I(d.lo)-labels[i])/(labels[i+1]-labels[i])
    l,r = price(i,I(b.hi)),price(i+1,I(b.hi))
    demand(l.hi>=r.lo and l.lo>=0 and r.lo>=0,"price direction")
    return (I(b.hi)*(l+(r-l)*t)/10**6).hi


def endpoint(ix,domain):
    label=LABELS[ix]
    err,bounds=budget(label)
    mid,r=SPEC.geometry()
    data=base(label)
    def visit(l,h,depth):
        b = mid+r*I(l,h)
        a,ex,ey = transfer(b,domain)
        z = transfer(b,point(label))[0]*b
        cent = weights((l+h)//2,(l+h)//2)
        half = I(h-(l+h)//2)
        co = [local_range(col,cent,half) for col in data]
        lift = price(ix,I(b.lo))
        adjust = N*(b*lift/10**6-ex/START-ey)
        penalty = taylor_exp(N*z,DEG)
        adjusted = [v+adjust*w for v,w in zip(co+[point("0")],penalty)]
        adjusted[0] -= err/START
        def verify(l,r):
            v=adjusted[-1].lo
            for c in reversed(adjusted[:-1]):
                v=c.lo+v*(l if v>=0 else r)//S
            if v>0 or (r-l)*4096<=S:
                return v
            h=(l+r)//2
            u=verify(l,h)
            return u if u<=0 else min(u,verify(h,r))
        check=verify(START.lo,END.hi)
        if check>0 and (adjust*END).lo>-S and 16*a.lo*a.lo*END.lo>S**3 and a.lo>0:
            return [dict(s=I(l,h).pair(),beta=b.pair(),lift=lift.pair(),correction=adjust.pair(),
                         gap=fmt(check),alpha_min=fmt(a.lo))]
        demand(depth<13,"not separated "+str((label,b.pair(),fmt(check))))
        m=(l+h)//2
        return visit(l,m,depth+1)+visit(m,h,depth+1)
    rows=visit(-S,S,0)
    contiguous(rows,"s",-S,S)
    print(label,len(rows),flush=True)
    return dict(label=label,bounds=bounds,rows=rows)


def run():
    info=provenance(CODE)
    for (_,a),(_,b) in zip(LEVELS,LEVELS[1:]):
        demand(all(v<=w for v,w in zip(a,b,strict=True)) and
               all(i>=j for i,j in zip(a,a[1:])) and all(i>=j for i,j in zip(b,b[1:])),"monotone")
    domains=[box(LABELS[i:i+2]) for i in range(len(LABELS)-1)]
    out=[dict(delta=d.pair(),faces=[endpoint(j,d) for j in (i,i+1)]) for i,d in enumerate(domains)]
    contiguous(out,"delta",point(".37").lo,point(".38").hi)
    demand(info==provenance(CODE),"source drift")
    return dict(**info,passed=True,panels=out,levels=LEVELS,anchors=LABELS,
                beta=["4.5","12"],x_min=fmt(START.lo),n=N,degree=DEG,depth=DEPTH,
                scope="Upper envelope only. Requires the near-field support check.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
