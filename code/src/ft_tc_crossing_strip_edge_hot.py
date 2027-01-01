"""Audit the same hot data for 1 <= u <= 2, with enlarged error budgets."""
import argparse
import gzip
import json
from pathlib import Path

from ft_tc_crossing_strip_edge_local import EDGE
from ft_tc_crossing_strip_hotaudit import (MODULES, matrix, NODES, major, RAD, STEP, D0, ONE,
                                           I, S, limits, power, scaled, fmt, point, demand,
                                           compress, transform, node, horner, dot, TAGS,
                                           verified, panels, cover, digest, provenance, write)
from ft_tc_crossing_strip_audit import negative_edge

CODE = (*MODULES,"crossing_strip_edge_hot","crossing_strip_edge_local",
        "crossing_strip_audit","crossing_strip_shift")


def budget(group):
    # beta interpolation at fixed real node, then real divided-difference in Delta.
    data = [limits(spec) for spec in group]
    bound = major(group[0])
    factor = I(sum(v.mag() *2**j for j,r in enumerate(matrix(NODES)) for v in r))
    rem = 144*power(STEP/RAD,7)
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
    u = I(S,2*S)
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
    info = provenance(CODE,[status,raw,proof])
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
    demand(info["hashes"]==provenance(CODE,[status,raw,proof])["hashes"],"source drift")
    return dict(**info,delta=EDGE.pair(),beta=["0","16/3"],passed=True,records=records,
                replay="One node per longitudinal field and beta panel, 14/1344 in all.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
