"""Uniform high-temperature exclusion for the lower field strip [0.37,0.38].

Reuse the Schur complement, positive trace criteria and outward node rules of
ft_tc_descent_heat. Build an independent grid and consume the nodes directly.
"""
import argparse
from math import factorial
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from ft_tc_descent_heat import (CODE, NODES, STEP, DEGREE,
    TAGS, provenance, S, ONE, ZERO, P, demand, power, point, write,
    matrix, limits, RAD, enclose, I, square, cos_lower, fmt, scaled, exp,
    transform, compress, dot, horner, contiguous, cover, upper)
from ft_tc_descent_heatgrid import (panels, roots, sym, times, trace, fields)

D0 = point(".375")
SOURCES = (*CODE,"threshold_strip_hot")


def groups():
    old = panels()
    return [[s._replace(label=fmt((D0+i*STEP).lo)) for i in NODES] for s in (old[0],old[-1]._replace(b1="9/2"))]


def node(spec,i):
    center,r = spec.geometry()
    b = center+r*roots(spec.n)[i]
    hscale = point("3") if spec.mode=="hot" else b
    demand(any(spec in g for g in groups()) and 0<b.lo<=b.hi<=point("5.34").lo and
           hscale.hi<=point("5.34").lo and DEGREE==180 and
           16*21**181*S<factorial(181),"Taylor budget")
    d = point(spec.label)
    w,v = (-b*(point(".4")+d/2)).exp(),(-b*d).exp()
    disc = ((1-v)*(1-v)+4*w*w).sqrt()
    u = 2/(1+v+disc)
    gap = disc*u
    x = P([ZERO,ONE]+[ZERO]*(spec.degree-1))
    A = sym(*[x*0+a*u for a in (ONE,w,v)])
    def segment(n,i=None,j=None,extra=0):
        return trace(spec,b,hscale,n,(i,j) if i is not None else None,extra)
    top = segment(2,extra=1)-2*(segment(1,0,0,1)+segment(1,1,1,1))+1+2*w*w+v*v
    dyn = (top*(u*u)).exact_zeros(2)
    total,active = [A],[A]
    for n in range(1,4):
        m = sym(*[segment(n,i,j)*power(u,n+1) for i,j in ((0,0),(0,1),(1,1))])
        removed = [times(active[j],total[n-j-1]) for j in range(n)]
        active.append([[(m[i][j]-sum(t[i][j] for t in removed)).exact_zeros(n)
                        for j in range(2)] for i in range(2)])
        total.append(m)
    z = sum((A[i][j].t[0]+(gap-1 if i==j else 0))*active[1][i][j].t[1]
            for i in range(2) for j in range(2))/gap
    row = dict(z=z,x=x,u=P(dyn.t[1:]),m=active,ring=segment(3)*power(u,3),gap=gap)
    polys,z,f = fields(row,b,point("1.35"),point(".65"),False)
    values = [v for key in TAGS for v in polys[key].t]+[z,f]
    return [[v.lo,v.hi] for v in values]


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


def reconstruct(group,h):
    spec = group[0]
    d = spec.degree
    sizes = [d+1,d+1,d+1,d-1,d+1,1,1]
    anchors = []
    for part in group:
        demand(spec._replace(label=part.label)==part,"geometry")
        values = [node(part,i) for i in range(part.n)]
        h.update(json.dumps(values,separators=(",",":")).encode("ascii"))
        data = [[I(*pair) for pair in row] for row in values]
        demand(all(len(v)==sum(sizes) for v in data),"row shape")
        anchors.append([compress(list(column)) for column in zip(*transform(data))])
        print(part.mode,part.label,flush=True)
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



def run():
    info = provenance(SOURCES)
    h = sha256()
    grids = groups()
    demand(grids[0][0].b0=="0" and grids[0][0].b1==grids[1][0].b0 and
           grids[1][0].b1=="9/2","panel seams")
    records = []
    for group in grids:
        at = reconstruct(group,h)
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
        contiguous(parts,"delta",scaled(".37"),scaled(".38"))
        records.append(dict(specs=[s._asdict() for s in group],bounds=bounds,pieces=parts))

    demand(info==provenance(SOURCES),"source drift")
    return dict(**info,passed=True,threads=1,delta=["0.37","0.38"],beta=["0","9/2"],
                product_bound=upper(),raw_nodes=h.hexdigest(),records=records,
                scope="T >= 2/9, all x > 0.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
