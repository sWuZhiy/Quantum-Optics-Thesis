"""All-field comparison beyond T=3/16 on 0.39 <= Delta <= 0.398."""
import argparse
from fractions import Fraction as F
import gzip
import json
from math import prod, ceil
from pathlib import Path

from ft_tc_excess_outer_heatgrid import (MODULES, groups, NODES, D0, STEP, DEGREE,
    node, TAGS, provenance, S, ONE, ZERO, P, demand, power, point, write)
from ft_tc_crossing_strip_hotaudit import (MODULES as SHARED, matrix, limits, RAD,
    enclose, I, square, cos_lower, fmt, scaled, exp, verified, box, transform,
    compress, weights, dot, horner, field_cells, contiguous)
from ft_tc_excess_outer_hot import BRIDGE, digest, quartic_box

CODE = tuple(dict.fromkeys((*MODULES,*SHARED,"excess_outer_hot","excess_outer_heat")))


def upper():
    """Bound prod_{j=-4}^4 |u-j| on |u|<=4 via rational intervals."""
    return ceil(max(prod(max(abs(l-j),abs(l+F(1,32)-j)) for j in NODES)
               for l in (F(i,32) for i in range(128))))


def circle(beta,mode):
    """Analytic majorants at complex distance .12 around any real interpolation point."""
    d_lo,d_hi = D0-4*STEP-RAD,D0+4*STEP+RAD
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
    factor = I(sum(v.mag()*4**i for i,r in enumerate(matrix(NODES)) for v in r))
    rem = power(STEP/RAD,9)*upper()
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


def cover(group,curves,error,info):
    spec = group[0]
    center,radius = spec.geometry()
    def visit(l,r,depth=0):
        s = I(l,r)
        b = center+radius*s
        w = weights(l,r)
        z = dot(curves["z"][0],w)+I(-error["z"],error["z"])
        k = point("3") if spec.mode=="hot" else b
        tail = 16*z*z*point(spec.end)-k*k
        if z.lo>0 and tail.lo>0:
            p = {key:P([dot(row,w) for row in curves[key]]) for key in TAGS}
            cells = field_cells(spec,p,max(error.values()),ZERO)
            if cells:
                return [dict(s=s.pair(),z=fmt(z.lo),tail=fmt(tail.lo),cells=cells)]
        demand(depth<15,"thermal subdivision "+str(s.pair()))
        m = (l+r)//2
        return visit(l,m,depth+1)+visit(m,r,depth+1)
    rows = visit(-S,S)
    contiguous(rows,"s",-S,S)
    for row in rows:
        contiguous(row["cells"],"x",0,scaled(spec.end))
        demand(min(scaled(row[key]) for key in ("z","tail"))>0,"tail margin")
        for cell in row["cells"]:
            x = box(cell["x"])
            if "ring" in cell:
                demand(x.lo>0 and scaled(cell["ring"])>0,"periodic criterion")
            else:
                margins = cell["schur"]
                demand(x.hi<=scaled(spec.schur) and set(margins)==set(TAGS[:-1])
                       and min(map(scaled,margins.values()))>0,"Schur criterion")
    return dict(specs=[q._asdict() for q in group],proof=info,rows=rows)


def run(folder):
    files = [folder/"heatgrid.json",folder/"heat.jsonl.gz",BRIDGE]
    info = provenance(CODE,files)
    grids = groups()
    rec = verified(files[0])
    demand(rec["passed"] and rec["hashes"]==provenance(MODULES,[files[1]])["hashes"]
           and rec["settings"]==[[s._asdict() for s in g] for g in grids]
           and rec["degree"]==DEGREE and rec["scale"]==S and rec["complete"]==1728,
           "heat grid")
    demand(grids[0][0].b0=="0" and grids[0][0].b1==grids[1][0].b0 and
           grids[1][0].b1=="16/3","panel seams")
    doc = json.loads(BRIDGE.read_bytes())
    demand(all(digest(BRIDGE.parents[3]/k)==v for k,v in doc["hashes"].items())
           and doc["model"]["bounds"]==[".137",".19",".39",".40026"],"bridge provenance")
    f = quartic_box(point(".1875"),point(".39")).v
    signs = doc["summary"]["signs"]
    demand(f.lo>0 and box(signs["beta"]["bounds"]).hi<0
           and box(signs["longitudinal"]["bounds"]).lo>0,"thermal seam")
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
            parts = visit(-4*S,4*S)
            contiguous(parts,"u",-4*S,4*S)
            contiguous(parts,"delta",scaled(".39"),scaled(".398"))
            records.append(dict(specs=[s._asdict() for s in group],bounds=bounds,pieces=parts))
        demand(not stream.read(),"unexpected nodes")
    demand(info["hashes"]==provenance(CODE,files)["hashes"],"source drift")
    return dict(**info,passed=True,delta=["0.39","0.398"],beta=["0","16/3"],
                bridge_F=f.pair(),product_bound=upper(),records=records,
                scope="T >= 3/16, all x > 0. Positive F check at d=.39,T=.1875.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.output.resolve().parent))
