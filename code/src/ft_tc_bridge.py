"""Continuous bridge between the two certified FT-TC windows, J=-1/5.

Axes increase in beta and Delta, never in T and Delta. This combines the
old fixed-point polynomial algebra with a new tensor and new field domain.
"""
import argparse
import gzip
import json
from pathlib import Path
import subprocess

import ft_tc_bridge_nodes as grid
import ft_tc_bridge_bounds as analytic
from ft_tc_enclosure import I, S, scaled, fmt
from ft_tc_global import P
from ft_tc_global_report import ROOT, sha, write
from ft_tc_open_trace import demand
from ft_tc_rectangle import derivative
from ft_tc_upper import ALL, LEFT, RIGHT, partition, fields, audit_partition
from ft_tc_upper_interp import build, Tensor, rescale

LAYOUT = dict(a4=1, a=1, W=41, shift=41, trace=41, det=38, ring=41)
END = scaled("1.6")
SOURCES = ("bridge", "bridge_nodes", "bridge_bounds", "upper_bounds", "upper",
           "upper_interp", "rectangle", "rectangle_nodes", "global", "open_trace",
           "sextic_box", "enclosure", "global_report")


def read_data(path):
    meta, raw = path/"nodes.json", path/"nodes.jsonl.gz"
    doc = json.loads(meta.read_bytes())
    demand(all(doc[k] == v for k,v in grid.model().items()), "worker settings")
    demand(doc["source"] == grid.sources() and sha(raw) == doc["sha256"], "source or data changed")
    check = path/"SHA256SUMS"
    if check.exists():
        demand(check.read_text("ascii").splitlines() ==
               [sha(p)+"  "+p.name for p in (meta,raw)], "worker manifest mismatch")
    rows = []
    with gzip.open(raw, "rt", encoding="ascii") as f:
        for i, line in enumerate(f):
            rec = json.loads(line)
            t, d = grid.coordinates(i)
            demand(rec["index"] == i and rec["T"] == t.pair() and rec["delta"] == d.pair(),
                   "node identity")
            demand({k:len(v) for k,v in rec["values"].items()} == LAYOUT, "node layout")
            if i in (0, grid.NB*grid.ND//2+17, grid.NB*grid.ND-1):
                demand(rec == grid.compute(i), "node replay")
            rows.append([I(*pair) for k in LAYOUT for pair in rec["values"][k]])
    demand(len(rows) == grid.NB*grid.ND, "node count")
    return build(rows,grid.NB,grid.ND,LAYOUT), [meta,raw]+([check] if check.exists() else [])


def checked_budget():
    proof = analytic.panel()
    demand(all(proof[k] == grid.model()[k] for k in ("bounds","grid","q","c"))
           and scaled(proof["x_R"][0]) == END and grid.DEGREE == 40, "analytic setup")
    return proof["budget"]


def topology_tasks():
    # Only the portions of the bottom and left where F has a fixed sign
    # are used. F crosses the LEFT Delta edge and the LOW T edge.
    b0,b1,d0,d1 = grid.axes()
    beta14 = rescale(I(scaled(".14")).inv(),b0,b1)
    beta185 = rescale(I(scaled(".185")).inv(),b0,b1)
    dlow = rescale(I(scaled(".4001")),d0,d1)
    return [
        ("beta", "F_beta", -1, ALL, ALL),
        ("longitudinal", "F_delta", 1, ALL, ALL),
        ("warm", "F", 1, LEFT, ALL),
        ("right", "F", 1, ALL, RIGHT),
        ("upper_peer", "F", -1, beta185, LEFT),
        ("bottom_to_peer", "F", -1, RIGHT, I(-S,dlow.hi)),
        ("old_cut", "F", 1, beta14, dlow),
    ]


def sign_proof(data, budget):
    b0,b1,d0,d1 = grid.axes()
    f = [[v[0] for v in row] for row in data["a4"]]
    db = list(zip(*(derivative(column) for column in zip(*f))))
    dd = [derivative(row) for row in f]

    def matrix(a, factor):
        return Tensor([[[v*factor] for v in row] for row in a])
    quantities = {"F":matrix(f,1), "F_beta":matrix(db,2/(b1-b0)),
                  "F_delta":matrix(dd,2/(d1-d0))}
    proofs = []
    for name,key,sign,s,t in topology_tasks():
        e = scaled(budget[key])
        def check(u,v):
            z = quantities[key].at(u,v)[0] + I(-e,e)
            if z.sign() == sign:
                return {"bound":z.pair()}
        cells = partition(s,t,check,1)
        proofs.append(dict(name=name,quantity=key,sign=sign,cells=cells))
        print(name, len(cells), flush=True)
    return proofs, quantities["F"]


def cover(data, f, budget):
    tensors = {k:Tensor(v) for k,v in data.items() if k != "a4"}
    ef, e = scaled(budget["F"]), scaled(budget["field"])
    def check(s,t):
        upper = f.at(s,t)[0].hi+ef
        if upper < 0:
            return {"negative": fmt(upper)}
        a = tensors["a"].at(s,t)[0].lo - e
        if a <= 0 or 16*a*a*END <= S**3:
            return None
        polynomials = {k:P(v.at(s,t)) for k,v in tensors.items() if k!="a"}
        tiles = fields(polynomials, END, e)
        if tiles:
            return dict(a_lower=fmt(a),fields=tiles)
    return partition(ALL,ALL,check,2)


def audit(proof):
    demand(proof["model"] == grid.model() and proof["budget"] == checked_budget()
           and scaled(proof["x_end"]) == END, "proof settings")
    signs = {}
    for job,test in zip(topology_tasks(),proof["signs"],strict=True):
        name,k,sign,s,t = job
        demand((test["name"],test["quantity"],test["sign"]) == (name,k,sign),"wrong sign task")
        audit_partition(test["cells"],s,t)
        intervals = [I(*map(scaled,row["bound"])) for row in test["cells"]]
        demand(all(v.sign() == sign for v in intervals),"unproved sign")
        signs[name] = dict(cells=len(intervals), bounds=I(min(v.lo for v in intervals),
                                                         max(v.hi for v in intervals)).pair())
    audit_partition(proof["cells"],ALL,ALL)
    alpha, ring, schur, h0 = [], [], [], []
    negative = 0
    for row in proof["cells"]:
        if "negative" in row:
            demand(scaled(row["negative"]) < 0 and "fields" not in row, "not strictly negative")
            negative += 1
            continue
        a = scaled(row["a_lower"])
        demand(a > 0 and 16*a*a*END > S**3, "far endpoint")
        alpha.append(a)
        edge = 0
        for tile in row["fields"]:
            left,right = map(scaled,tile["x"])
            demand(left == edge < right and ("schur" in tile) != ("ring" in tile), "field gap")
            if "schur" in tile:
                v = tile["schur"]
                demand(set(v)=={"W","shift","trace","det"} and min(map(scaled,v.values()))>0,
                       "nonpositive Schur test")
                schur.append(scaled(v["det"]))
                if left == 0:
                    h0.append(schur[-1])
            else:
                demand(left > 0 and scaled(tile["ring"]) > 0, "invalid periodic test")
                ring.append(scaled(tile["ring"]))
            edge = right
        demand(edge == END, "incomplete field cover")
    demand(len(h0) == len(alpha) > 0, "missing origin")
    return dict(signs=signs, boxes=len(proof["cells"]), negative=negative, tested=len(alpha),
                alpha_min=fmt(min(alpha)), schur=len(schur), H_min=fmt(min(schur)),
                H0_min=fmt(min(h0)), ring=len(ring), R3_min=fmt(min(ring)) if ring else None)


def solve(path):
    budget = checked_budget()
    data,files = read_data(path)
    print("verified nodes and transformed",flush=True)
    signs, f = sign_proof(data,budget)
    cells = cover(data,f,budget)
    files.extend(Path(__file__).with_name("ft_tc_"+k+".py") for k in SOURCES)
    proof = dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                 hashes={p.relative_to(ROOT).as_posix():sha(p) for p in files}, seed=None,
                 model=grid.model(),budget=budget,x_end=fmt(END),signs=signs,cells=cells)
    proof["summary"] = audit(proof)
    print(proof["summary"],flush=True)
    return proof


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path,required=True)
    ap.add_argument("--output", type=Path,required=True)
    args = ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,solve(args.input.resolve()))
