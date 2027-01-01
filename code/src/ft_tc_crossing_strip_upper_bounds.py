"""Transport nonzero margins from d=.4 and d=.4001, and enclose the hot strip."""
import argparse
import gzip
import json
from pathlib import Path

from ft_tc_crossing_strip_upper_local import UPPER
from ft_tc_crossing_strip_upper_grid import SPEC, TAGS, MODULES, hashes, node as new_node
from ft_tc_crossing_strip_edge_far import (CODE, SPEC as OLD, panel, transfer as old_transfer,
                                           END, MAX_X, Jet, ONE, ZERO, power, spectrum, box)
from ft_tc_crossing_strip_edge_hot import (CODE as HOT, matrix, NODES, major, RAD, STEP, D0,
                                           I, S, limits, power, scaled, fmt, point, demand,
                                           compress, transform, node, horner, dot, verified,
                                           panels, cover, digest, provenance, write, negative_edge)

SOURCES = tuple(dict.fromkeys((*MODULES,*CODE,*HOT,"crossing_strip_upper_local",
                               "crossing_strip_upper_bounds")))


def transfer(beta):
    """Upper d curvature of log lambda(0) + beta*alpha*x, for each fixed beta,x."""
    d = Jet(UPPER,ONE)
    a = d+point(".8")
    v,w = (-d*beta).exp(),(-a*beta/2).exp()
    u = 2*w/(1-v+((1-v)*(1-v)+4*w*w).sqrt())
    lam = 1+u*w
    J = lambda z:(1-(-z*beta).exp())/z
    alpha = (J(a)+2*u*w*J(d)+u*u*v*v*J(point(".8")-d))/(4*lam*lam*(1+u*u))
    log2 = lam.dd/lam.v-power(lam.d/lam.v,2)
    linear2 = alpha.dd*beta
    eps = power(I(UPPER.hi-UPPER.lo),2)/8
    gap = eps*(I(max(0,log2.hi))/MAX_X+I(max(0,linear2.hi)))
    return dict(alpha=alpha.v,log2=log2,z2=linear2,e=I(gap.hi))



def read(status,raw):
    rec = verified(status)
    demand(rec["hashes"]==hashes() and rec["spec"]==SPEC._asdict() and rec["scale"]==S
           and rec["sha256"]==digest(raw) and rec["complete"]==SPEC.n and rec["phase"]=="complete"
           and rec["exit"]==0,"grid provenance")
    d = SPEC.degree
    sizes = [d+1,d+1,d+1,d-1,d+1,1,1]
    rows = []
    with gzip.open(raw,"rt",encoding="ascii") as stream:
        for i in range(SPEC.n):
            j,v = json.loads(next(stream))
            demand(i==j and len(v)==sum(sizes),"shape")
            if i in (0,127,SPEC.n-1):
                demand(v==new_node(i),"edge replay")
            rows.append([I(*cell) for cell in v])
        demand(not stream.read(),"unexpected data")
    cols = [compress(list(c)) for c in zip(*transform(rows))]
    i,out = 0,{}
    for key,size in zip((*TAGS,"z","f"),sizes,strict=True):
        out[key] = cols[i:i+size]
        i += size
    return out



def compare(rows):
    reserve = []
    for row in rows:
        b = box(row["beta"])
        price = transfer(b)
        effective = box(row["e"])
        demand(effective.pair()==old_transfer(b)["e"].pair(),"old subpanel price")
        tail = 16*power(price["alpha"],2)*END-1
        delta = effective-price["e"]
        demand(min(delta.lo,tail.lo,price["alpha"].lo)>0,"longitudinal transport")
        reserve.append((delta.lo,tail.lo))
    return dict(price=fmt(min(v for v,w in reserve)),tail=fmt(min(w for v,w in reserve)))


def far(left,status,raw):
    prior = verified(left)
    demand(prior["passed"] and prior["delta"][1]==fmt(UPPER.lo) and
           prior["right"]["spec"]==OLD._asdict() and
           SPEC._replace(label=OLD.label)==OLD and SPEC.label==fmt(UPPER.hi),"panel alignment")
    before,after = spectrum(OLD),spectrum(SPEC)
    demand([z.pair() for z in before[:5]]==[z.pair() for z in after[:5]] and
           before[-1].hi>=after[-1].hi,"ellipse majorant")
    # At d>=.4 the two terms in the squared off-diagonal norm decrease with d.
    low = point(".8")-I(UPPER.hi)
    x = point(SPEC.schur)
    bound = -12+1/low+17*x/(4*low*low)
    demand(bound.hi<0 and SPEC.b0=="6" and SPEC.b1=="50/3","norm derivative")
    right = panel(read(status,raw))
    return dict(left_gap=compare(prior["right"]["rows"]),right_gap=compare(right["rows"]),
                anchor=SPEC._asdict(),constants_from=OLD._asdict(),norm_derivative=fmt(bound.hi),
                right=right)


def budget(group):
    # beta interpolation at fixed real node, then real divided-difference in Delta.
    data = [limits(spec) for spec in group]
    bound = major(group[0])
    factor = I(sum(v.mag()*3**j for j,r in enumerate(matrix(NODES)) for v in r))
    rem = 36*power(STEP/RAD,7)
    field = I(max(scaled(r["errors"]["field"]) for r in data))*factor
    z = I(max(scaled(r["errors"]["z0"]) for r in data))*factor
    errors = {k:(rem*v+(z if k=="z" else field)).hi for k,v in bound.items()}
    return errors,dict(Delta_major={k:fmt(v.hi) for k,v in bound.items()},
                        beta_major=data,cardinal_sum=fmt(factor.hi),factor=fmt(rem.hi),
                        errors={k:fmt(v) for k,v in errors.items()})


def reconstruct(group,stream,index):
    """Transform in beta first. Keep the last interval field coefficient intact."""
    spec = group[0]
    labels = [point(s.label).lo for s in group]
    demand(labels==[(D0+i*STEP).lo for i in NODES],"longitudinal nodes")
    d = spec.degree
    sizes = [d+1,d+1,d+1,d-1,d+1,1,1]
    anchors = []
    for offset,part in enumerate(group):
        demand(spec._replace(label=part.label)==part,"geometry")
        values = []
        for i in range(part.n):
            j,k,row = json.loads(next(stream))
            demand((j,k,len(row))==(index+offset,i,sum(sizes)),"worker row")
            if i==(offset*13+3)%part.n:
                demand(row==node(part,i),"node replay")
            values.append([I(*v) for v in row])
        anchors.append([compress(list(column)) for column in zip(*transform(values))])
    transform_d = matrix(NODES)
    u = I(2*S,11*S//5)
    columns = []
    for h in zip(*anchors):
        col = [horner([dot(r,v) for r in transform_d],u) for v in zip(*h)]
        columns.append(col)
    offset,by_name = 0,{}
    for name,k in zip((*TAGS,"z","f"),sizes,strict=True):
        by_name[name] = columns[offset:offset+k]
        offset += k
    return by_name




def run(folder):
    status,raw,proof = folder/"hot"/"status.json",folder/"hot"/"grid.jsonl.gz",folder/"audit.json"
    files = [folder/"edge-far.json",folder/"upper"/"status.json",folder/"upper"/"grid.jsonl.gz"]
    inputs = [status,raw,proof,*files]
    info = provenance(SOURCES,inputs)
    middle = far(*files)
    rec = verified(status)
    demand(rec["sha256"]==digest(raw) and verified(proof)["passed"],"hot input")
    records = []
    specs = panels()
    with gzip.open(raw,"rt",encoding="ascii") as stream:
        for i in (0,7):
            group = specs[i:i+7]
            curves = reconstruct(group,stream,i)
            extra,doc = budget(group)
            observations = [negative_edge(s,b) for s,b in zip(group,doc["beta_major"],strict=True)]
            # Embed the extra error in the constant mode and let cover add
            # its original allowance once more. The unused f is not tested.
            for k,v in extra.items():
                curves[k][0][0] += I(-v,v)
            result = cover(group,curves)
            print(group[0].mode,len(result["rows"]),flush=True)
            records.append(dict(**result,extra=doc,negative_beta=observations))
        demand(not stream.read(),"unexpected data")
    demand(info["hashes"]==provenance(SOURCES,inputs)["hashes"],"source drift")
    return dict(**info,delta=UPPER.pair(),passed=True,middle=middle,
                far_T=[".06",".166"],x_min=fmt(MAX_X.lo),hot_beta=["0","16/3"],records=records)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
