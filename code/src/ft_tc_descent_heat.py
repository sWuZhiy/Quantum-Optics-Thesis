"""All-field comparison for beta <= 4.5 on 0.38 <= Delta <= 0.39."""
import argparse
from fractions import Fraction as F
import gzip
import json
from math import prod, ceil
from pathlib import Path

from ft_tc_descent_heatgrid import (MODULES, groups, NODES, D0, STEP, DEGREE,
    node, TAGS, provenance, S, ONE, ZERO, P, demand, power, point, write)
from ft_tc_crossing_strip_hotaudit import (MODULES as SHARED, matrix, limits, RAD,
    enclose, I, square, cos_lower, fmt, scaled, exp, verified, box, transform,
    compress, weights, dot, horner, field_cells, contiguous)
from ft_tc_excess_outer_heat import cover

CODE = tuple(dict.fromkeys((*MODULES,*SHARED,"excess_outer_heat","descent_heat")))


def upper():
    """Bound prod_{j=-5}^5 |u-j| on |u|<=5 via rational intervals."""
    return ceil(max(prod(max(abs(l-j),abs(l+F(1,32)-j)) for j in NODES)
               for l in (F(i,32) for i in range(160))))


def circle(beta,mode):
    """Analytic majorants at complex distance .12 around any real interpolation point."""
    d_lo,d_hi = D0-5*STEP-RAD,D0+5*STEP+RAD
    w = (-beta*I((point(".8")+d_lo).lo,(point(".8")+d_hi).hi)/2).exp()
    v = (-beta*I(d_lo.lo,d_hi.hi)).exp()
    phi = beta*RAD
    u,V = I(w.lo),I(w.hi)
    a,b = I(v.lo),I(v.hi)
    angle = I(phi.hi)
    disc = square(1-b)-square(b*angle)+4*square(u)*cos_lower(angle)
    demand(b.hi<=S and d_lo.lo>0 and d_hi.hi<scaled(".8") and disc.lo>0,"discriminant")
    lam = (1+a*cos_lower(angle)+disc.sqrt())/2
    diag = square(1-a)+b*square(angle)
    proj = ((1+(diag+4*square(V))/disc)/2).sqrt()
    k = point("3") if mode=="hot" else I(beta.hi)
    def dwell(rate):
        return ONE if not beta.lo else I(min(S,(I(beta.lo)*rate).inv().hi))
    z = square(k)*proj/(4*square(lam))*(dwell(point(".8")+d_lo)+
                       2*V*dwell(d_lo)+square(b)*dwell(point(".8")-d_hi))
    return k,lam.inv(),z


def major(spec):
    edges = [enclose(F(spec.b0)+(F(spec.b1)-F(spec.b0))*j/256) for j in range(257)]
    maxima = {name:0 for name in (*TAGS,"z")}
    q = point("1.35")
    r,end = point(spec.schur),point(spec.end)
    for a,b in zip(edges,edges[1:]):
        k,B,z = circle(I(a.lo,b.hi),spec.mode)
        arg = k*r.sqrt()/2
        m = (arg.exp()+(-arg).exp())/2-1
        b2,D = 4*m*B*B,2*m*B
        L = exp(z*r)
        theta = point(".65")*r
        W = 2*q*L+q*q*r+D*D/r
        C = square(L+theta)*(L+2*B)+(L+2*theta)*b2+D*b2
        G = W*C+2*q*square(D+theta)*b2
        ring = exp(3*z*end)+8*power(B,3)*exp(3*k*end.sqrt()/2)
        values = dict(W=W,shift=L+theta,trace=2*G,det=square(G/r),ring=ring,z=z)
        for key,t in values.items():
            maxima[key] = max(maxima[key],t.hi)
    return {k:I(v) for k,v in maxima.items()}


def budget(group):
    # beta interpolation at fixed real node, then real divided-difference in Delta.
    data = [limits(spec) for spec in group]
    bound = major(group[0])
    factor = I(sum(v.mag()*5**i for i,r in enumerate(matrix(NODES)) for v in r))
    rem = power(STEP/RAD,11)*upper()
    field = I(max(scaled(r["errors"]["field"]) for r in data))*factor
    z = I(max(scaled(r["errors"]["z0"]) for r in data))*factor
    errors = {k:(rem*v+(z if k=="z" else field)).hi for k,v in bound.items()}
    return errors,dict(Delta_major={k:fmt(v.hi) for k,v in bound.items()},
                        beta_major=data,cardinal_sum=fmt(factor.hi),factor=fmt(rem.hi),
                        errors={k:fmt(v) for k,v in errors.items()})


def reconstruct(group,stream,index):
    spec = group[0]
    labels = [point(s.label).lo for s in group]
    demand(labels==[(D0+i*STEP).lo for i in NODES],"longitudinal nodes")
    d = spec.degree
    sizes = [d+1,d+1,d+1,d-1,d+1,1,1]
    anchors = []
    for offset,part in enumerate(group):
        demand(spec._replace(label=part.label)==part,"geometry")
        demand(point(part.label).hi<=scaled(".4"),"bond energy")
        values = []
        for i in range(part.n):
            g,j,k,row = json.loads(next(stream))
            demand((g,j,k,len(row))==(index,offset,i,sum(sizes)),"node index")
            if i==(offset*13+3)%part.n:
                demand(row==node(part,i),"node replay")
            values.append([I(*v) for v in row])
        anchors.append([compress(list(column)) for column in zip(*transform(values))])
    transform_d = matrix(NODES)
    columns = [[[dot(r,v) for r in transform_d] for v in zip(*h)]
               for h in zip(*anchors)]
    def at(u):
        offset,by_name = 0,{}
        for name,k in zip((*TAGS,"z","f"),sizes,strict=True):
            by_name[name] = [[horner(c,u) for c in line] for line in columns[offset:offset+k]]
            offset += k
        return by_name
    return at


def run(folder):
    files = [folder/"heatgrid.json",folder/"heat.jsonl.gz"]
    info = provenance(CODE,files)
    grids = groups()
    rec = verified(files[0])
    demand(rec["passed"] and rec["hashes"]==provenance(MODULES,[files[1]])["hashes"]
           and rec["settings"]==[[s._asdict() for s in g] for g in grids]
           and rec["degree"]==DEGREE and rec["scale"]==S and rec["complete"]==2112,
           "heat grid")
    demand(grids[0][0].b0=="0" and grids[0][0].b1==grids[1][0].b0 and
           grids[1][0].b1=="9/2","panel seams")
    records = []
    with gzip.open(files[1],"rt",encoding="ascii") as stream:
        for j,group in enumerate(grids):
            at = reconstruct(group,stream,j)
            errors,bounds = budget(group)
            def visit(l,r,depth=0):
                s = I(l,r)
                try:
                    out = cover(group,at(s),errors,None)
                except ArithmeticError as e:
                    if depth>=8 or not str(e).startswith("thermal subdivision"):
                        raise
                    m = (l+r)//2
                    return visit(l,m,depth+1)+visit(m,r,depth+1)
                print(group[0].mode,s.pair(),len(out["rows"]),flush=True)
                return [dict(delta=(D0+STEP*s).pair(),u=s.pair(),rows=out["rows"])]
            parts = visit(-5*S,5*S)
            contiguous(parts,"u",-5*S,5*S)
            contiguous(parts,"delta",scaled(".38"),scaled(".39"))
            records.append(dict(specs=[s._asdict() for s in group],bounds=bounds,pieces=parts))
        demand(not stream.read(),"unexpected nodes")
    demand(info["hashes"]==provenance(CODE,files)["hashes"],"source drift")
    return dict(**info,passed=True,delta=["0.38","0.39"],beta=["0","9/2"],
                product_bound=upper(),records=records,
                scope="T >= 2/9, all x > 0.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.output.resolve().parent))
