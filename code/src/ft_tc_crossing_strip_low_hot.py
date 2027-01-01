"""Reuse the seven hot anchors with the lower one-sided interpolation factors."""
import argparse
import gzip
import json
from pathlib import Path

from ft_tc_crossing_strip_fold_bounds import (CODE, TAGS, budget, I, S, NODES, D0, STEP,
    demand, point, compress, transform, node, matrix, horner, dot, panels, cover, digest,
    provenance, write, negative_edge, verified)
from ft_tc_crossing_strip_low_local import LOW, SOURCES

MODULES = tuple(dict.fromkeys((*CODE,*SOURCES,"crossing_strip_low_hot")))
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
    u = I(-2*S,-S)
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
    inputs = [status,raw,proof]
    info = provenance(MODULES,inputs)
    # On -2<=u<=-1, |u(u^2-1)(u^2-4)(u^2-9)| <= 2*3*3*8.
    demand(((LOW-D0)/STEP).pair()==["-2","-1"],"new domain")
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
    demand(info["hashes"]==provenance(MODULES,inputs)["hashes"],"source drift")
    return dict(**info,delta=LOW.pair(),passed=True,hot_beta=["0","16/3"],records=records)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
