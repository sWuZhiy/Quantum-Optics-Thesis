"""Global-onset certificate on T=.185..26, Delta=.12..39 at fixed J=-.2.

Only validated interval signs are used. See finite-t-upper.md for how the
three panels and the narrow temperature extension cover the rectangle.
"""
import argparse
import json
from pathlib import Path
import subprocess
from ft_tc_enclosure import I, S, fmt, scaled
from ft_tc_global import P
from ft_tc_open_trace import demand
from ft_tc_global_report import ROOT, OLD, sha, write
from ft_tc_upper_interp import read, axes, rescale, gradients, Tensor, nodes, core
import ft_tc_upper_bounds as analytic

ALL = I(-S,S)
LEFT, RIGHT = I(-S), I(S)


def jobs(panel):
    """First axis s increases with beta, second axis t increases with Delta."""
    yield "Fb", -1, ALL, ALL
    if panel=="core":
        beta = rescale(I(scaled(".246")).inv(),*axes(panel)[:2])
        edge = scaled("-.8")
        yield "F",-1,beta,ALL                  # entire lower part by monotonicity
        yield "F",-1,LEFT,I(edge,S)           # T=.247
        yield "Fd",-1,I(-S,beta.hi),I(-S,edge)
    elif panel=="cap":
        yield "F",1,LEFT,ALL
        yield "Fd",-1,ALL,I(-S,-S//2)
        yield "Fdd",1,ALL,I(-S//2,S//5)
        yield "Fd",1,ALL,I(S//5,S)
    else:
        yield "Fd",1,ALL,ALL
        yield "F",1,LEFT,ALL
        yield "F",-1,RIGHT,ALL


def topology(panel,data,budget):
    names = dict(F="F", Fb="F_beta", Fd="F_delta", Fdd="F_delta_delta")
    fs = gradients(panel,data["a4"])
    tensors = {k:Tensor([[[v] for v in row] for row in mat]) for k,mat in fs.items()}
    proofs = []
    for k,target,bs,dt in jobs(panel):
        err = scaled(budget[names[k]])
        def check(s,t):
            z = tensors[k].at(s,t)[0]+I(-err,err)
            if z.sign()==target:
                return dict(bound=z.pair())
        proof = partition(bs,dt,check,2 if panel=="cap" else 1)
        proofs.append(dict(quantity=k,sign=target,s=bs.pair(),t=dt.pair(),cells=proof))
    return proofs,tensors["F"]


def partition(s,t,check,beta_weight):
    """Binary dissection. Record the subdivision path for exact replay."""
    out = []
    def visit(u,v,path):
        result = check(u,v)
        if result is not None:
            out.append(dict(path=path,s=u.pair(),t=v.pair(),**result))
            return
        demand(len(path)<32,"undecided parameter box "+str((u.pair(),v.pair())))
        b = (u.hi-u.lo) > (v.hi-v.lo)*beta_weight
        l = u if b else v
        demand(l.hi-l.lo>1,"cannot bisect")
        m = (l.hi+l.lo)//2
        for digit,part in enumerate((I(l.lo,m),I(m,l.hi))):
            visit(part if b else u,v if b else part,path+("s" if b else "t")+str(digit))
    visit(s,t,"")
    audit_partition(out,s,t)
    return out


def audit_partition(cells,s,t):
    """Reconstruct all children including thin endpoint tests."""
    leaves = {row["path"]:row for row in cells}
    demand(len(cells)==len(leaves),"duplicate parameter tile")
    branches = {path[:i]:path[i] for path in leaves for i in range(0,len(path),2)}
    def visit(u,v,path):
        row = leaves.pop(path,None)
        if row:
            demand(row["s"]==u.pair() and row["t"]==v.pair(),"cell coordinates")
            return
        ax = branches.get(path)
        demand(ax in ("s","t"),"missing child")
        l = u if ax=="s" else v
        m = (l.lo+l.hi)//2
        demand(l.lo<m<l.hi,"empty split")
        for digit,part in enumerate((I(l.lo,m),I(m,l.hi))):
            visit(part if ax=="s" else u,v if ax=="s" else part,path+ax+str(digit))
    visit(s,t,"")
    demand(not leaves,"overlapping leaves")


def fields(p,end,err):
    def visit(a,b,depth):
        cell = I(a,b)
        if a>0 and "ring" in p:
            z = p["ring"].interval(cell).lo-err
            if z>0:
                return [dict(x=cell.pair(),ring=fmt(z))]
        lower = {k:p[k].interval(cell).lo-err for k in ("W","shift","trace","det")}
        if min(lower.values())>0:
            return [dict(x=cell.pair(),schur={k:fmt(v) for k,v in lower.items()})]
        if depth>=8:
            return None
        m = (a+b)//2
        first = visit(a,m,depth+1)
        if not first:
            return None
        last = visit(m,b,depth+1)
        return first+last if last else None
    return visit(0,end,0)


def field_domain(panel, data, f, budget):
    if panel=="core":
        return []
    end = scaled("1.2" if panel=="cap" else "1.45")
    tensors = {k:Tensor(mat,extra=(panel=="cap")) for k,mat in data.items() if k!="a4"}
    parts = [(ALL,ALL,"field")]
    if panel=="cap":
        beta = rescale(I(scaled(".246")).inv(),*axes(panel)[:2])
        # Only intersections with T>=.246 are used, including the rounded edge.
        parts.append((I(S,beta.hi),I(-S,scaled("-.8")),"extended_field"))
    runs = []
    for bs,dt,key in parts:
        err = scaled(budget[key])
        def check(s,t):
            if key=="field":
                z = f.at(s,t)[0].hi+scaled(budget["F"])
                if z<0:
                    return dict(negative=fmt(z))
            a = tensors["a"].at(s,t)[0].lo-err
            if a<=0 or 16*a*a*end<=S**3:
                return None
            p = {k:P(v.at(s,t)) for k,v in tensors.items() if k!="a"}
            tiles = fields(p,end,err)
            if tiles:
                edge = 0
                for tile in tiles:
                    l,r = map(scaled,tile["x"])
                    demand(l==edge<r and ("schur" in tile or l>0),"field coverage")
                    edge = r
                demand(edge==end,"field endpoint")
                return dict(a_lower=fmt(a),fields=tiles)
        proof = partition(bs,dt,check,4 if panel=="cap" else 1)
        runs.append(dict(s=bs.pair(),t=dt.pair(),x_end=fmt(end),error=fmt(err),key=key,cells=proof))
    return runs


def bounds_for(panel):
    result = analytic.panel(panel,analytic.BLOCKS[panel])
    grid = ((core.N,core.N,*core.BOUNDS) if panel=="core" else nodes.PANELS[panel])
    demand(tuple(result["grid"])+tuple(result["bounds"])==grid,"incompatible analytic budget")
    return result["budget"]


def solve(panel,data):
    budget = bounds_for(panel)
    tests,f = topology(panel,data,budget)
    print(panel,"topology cells",[len(test["cells"]) for test in tests],flush=True)
    runs = field_domain(panel,data,f,budget)
    print(panel,"field cells",[len(r["cells"]) for r in runs],flush=True)
    return dict(budget=budget,topology=tests,coverage=runs)


def evaluate(panel,base):
    data,files = read(panel,base)
    print(panel,"interpolation complete",flush=True)
    out = solve(panel,data)
    programs = ("upper","upper_core","upper_nodes","upper_interp","upper_bounds",
                "rectangle","rectangle_nodes","global","enclosure","open_trace","sextic_box","global_report")
    files += [Path(__file__).with_name("ft_tc_"+s+".py") for s in programs]
    return dict(seed=None,J="-0.2",omega="1",panel=panel,
                base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                hashes={p.relative_to(ROOT).as_posix():sha(p) for p in files},**out)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--panel",choices=("cap","core","arm"),required=True)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,evaluate(args.panel,args.input.resolve()))
