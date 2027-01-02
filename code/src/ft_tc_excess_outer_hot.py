"""High-temperature elimination at and below the photon-excess threshold."""
import argparse
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

from ft_tc_crossing_strip_edge_hot import (CODE, TAGS, I, S, NODES, D0, STEP,
    demand, point, compress, transform, node, matrix, horner, dot, panels, cover, digest,
    provenance, write, negative_edge, verified)
from ft_tc_crossing_strip_fold_bounds import CODE as SHARED, budget
from ft_tc_enclosure import quartic_box
from ft_tc_scale_field import box
from ft_tc_global_report import ROOT

MODULES = tuple(dict.fromkeys((*CODE,*SHARED,"excess_outer_hot")))
BRIDGE = ROOT/"results/runs/2027-01-01-ft-tc-bridge/proof.json"
STRIP = ROOT/"results/runs/2027-01-02-ft-tc-crossing/strip"
DELTA = box([".3975",".398"])


def bridge():
    """Reuse the F>=0 global comparison only after verifying F at the lower corner."""
    prior = json.loads(BRIDGE.read_bytes())
    model = prior["model"]
    demand((model["J"],model["omega"],prior["seed"])==("-0.2","1",None)
           and model["bounds"]==[".137",".19",".39",".40026"],"bridge model")
    demand(all(digest(ROOT/k)==v for k,v in prior["hashes"].items()),"bridge hashes")
    s = prior["summary"]
    signs = s["signs"]
    demand(box(signs["beta"]["bounds"]).hi<0<box(signs["longitudinal"]["bounds"]).lo
           and s["tested"]+s["negative"]==s["boxes"]
           and min(F(s[k]) for k in ("H_min","R3_min"))>0
           and 16*F(s["alpha_min"])**2*F(prior["x_end"])>1,"bridge comparison")
    t = point(".166")
    f = quartic_box(t,I(DELTA.lo)).v
    demand(f.lo>0,"warm F")
    return dict(T=[".166","0.1875"],corner_F=f.pair(),
                dF_beta=signs["beta"]["bounds"],dF_delta=signs["longitudinal"]["bounds"])


def curvature():
    """Numerator in the seven-node interpolation remainder at |u| in [2,3]."""
    q = (DELTA-D0)/STEP
    demand(q.pair()==["-3","-2"] and NODES==tuple(range(-3,4)),"hot nodes")
    upper = max(y*(y*y-1)*(y*y-4)*(9-(y-F(1,8))**2)
                for y in [2+F(j,8) for j in range(1,9)])
    demand(upper<144,"seven-node remainder")
    return str(upper)


def reconstruct(group,stream,index):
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
    u = (DELTA-D0)/STEP
    columns = [[horner([dot(r,v) for r in transform_d],u) for v in zip(*h)]
               for h in zip(*anchors)]
    offset,by_name = 0,{}
    for name,k in zip((*TAGS,"z","f"),sizes,strict=True):
        by_name[name] = columns[offset:offset+k]
        offset += k
    return by_name


def run():
    status,raw,proof = STRIP/"hot/status.json",STRIP/"hot/grid.jsonl.gz",STRIP/"audit.json"
    files = [status,raw,proof,BRIDGE]
    info = provenance(MODULES,files)
    prior = bridge()
    factor = curvature()
    rec = verified(status)
    demand(rec["sha256"]==digest(raw) and verified(proof)["passed"],"hot input")
    records = []
    specs = panels()
    demand(specs[0].b0=="0" and specs[0].b1==specs[7].b0 and specs[7].b1=="16/3",
           "temperature coverage")
    with gzip.open(raw,"rt",encoding="ascii") as stream:
        for i in (0,7):
            group = specs[i:i+7]
            curves = reconstruct(group,stream,i)
            extra,doc = budget(group)
            observations = [negative_edge(s,b) for s,b in zip(group,doc["beta_major"],strict=True)]
            for k,v in extra.items():
                curves[k][0][0] += I(-v,v)
            result = cover(group,curves)
            print(group[0].mode,len(result["rows"]),flush=True)
            records.append(dict(**result,extra=doc,negative_beta=observations))
        demand(not stream.read(),"unexpected data")
    demand(info["hashes"]==provenance(MODULES,files)["hashes"],"source drift")
    return dict(**info,delta=DELTA.pair(),hot_beta=["0","16/3"],bridge=prior,
                product_bound=factor,passed=True,records=records,
                scope="All positive fields for T >= .166, thermodynamic limit.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run())
