"""Temperature-independent spatial traces up to h^20, sampled in beta."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from math import factorial
from pathlib import Path
import json

from ft_tc_enclosure import I, S, ONE, ZERO, fmt
from ft_tc_global_report import sha, write
from ft_tc_open_trace import demand
from ft_tc_scale_coeff import _known
from ft_tc_scale_field import point, power, dot, weights, roots, provenance, N
from ft_tc_strong_trace import BASE, DEPTH, JOBS
from ft_tc_upper_join import verified

CENTER,WIDTH = point("11.5"),point("5.5")
FIELDS = ("0.3985","0.3995")
CODE = ("strong_moments","strong_trace","deep_trace","enclosure","global_report",
        "open_trace","scale_coeff","scale_field","rectangle","rectangle_nodes","upper_join")


def load(path,label,n,order):
    obj = verified(path)
    demand(order<=JOBS[label,n]==obj["order"] and
           (obj["base"],obj["n"],obj["delta"],obj["degree"],obj["scale_digits"])
           ==(BASE,n,label,DEPTH,60),"ring")
    table = [[I(*p) for p in row[:order+1]] for row in obj["values"]]
    demand(len(table)==DEPTH+1 and all(len(row)==order+1 for row in table),"dimensions")
    demand(table[0][0].lo==table[0][0].hi==S*2**n and not table[1][0].mag(),"identity")
    demand(table[2][1].lo==table[2][1].hi==S*n*2**(n-2),"two flips")
    d = point(label)
    demand(not (table[2][0]-n*(point(".04")+d*d/4)*2**n).sign(),"classical energy")
    demand(all(v.hi-v.lo<=1 for row in table for v in row),"power width")
    status = path.with_name("status.json")
    if status.exists():
        rec = json.loads(status.read_bytes())
        demand((rec["phase"],rec["exit"],rec["n"],rec["delta"],rec["hash"],rec["sha256"])
               ==("complete",0,n,label,sha(path),obj["hashes"]["code/src/ft_tc_strong_trace.py"]),
               "worker provenance")
    return table


def spectrum(beta,d,tables,order):
    demand(6*S<=beta.lo<=beta.hi<=20*S,"beta")
    a,b = [(beta*(point(".2")+q*d/2)).exp() for q in (1,-1)]
    gap = ((a-b)*(a-b)+4*(-2*beta/5).exp()).sqrt()
    lam = (a+b+gap)/2
    rho = (a+b-gap)/(2*lam)
    demand(0<rho.lo<=rho.hi<S,"isolated root")
    y = []
    for n in (order+1,order+2):
        table = tables[n]
        line = table[-1]
        for k in range(DEPTH,0,-1):
            line = [v+beta*w/k for v,w in zip(table[k-1],line,strict=True)]
        norm = power(lam,n)
        values = [(u+I(-1,1))/norm for u in line]
        demand(not (values[0]-1-power(rho,n)).sign(),"classical partition")
        y.append(values)
    p,q,log = [ONE],[rho],[ZERO]
    for k in range(1,order+1):
        l,u = [(v[k]-_known(p,n)-_known(q,n))/n
               for n,v in zip((order+1,order+2),y,strict=True)]
        p.append((u-rho*l)/(1-rho))
        q.append((l-u)/(power(rho,order)*(1-rho)))
        log.append(p[k]-sum((i*log[i]*p[k-i] for i in range(1,k)),ZERO)/k)
    return [-v/beta for v in log[1:]]


def sample(item):
    folder,order,label = item
    paths = {n:folder/"worker"/f"{label[2:]}-{n}"/"trace.json" for n in (order+1,order+2)}
    tables = {n:load(path,label,n,order) for n,path in paths.items()}
    nodes = roots(N)
    basis = list(zip(*(weights(z) for z in nodes)))
    items = [spectrum(CENTER+WIDTH*z,point(label),tables,order) for z in nodes]
    curves = [[(dot(a,b)*(1 if i==0 else 2)/N).pair()
               for i,a in enumerate(basis)] for b in zip(*items)]
    return dict(delta=label,curves=curves),list(paths.values())


def run(folder,order,workers):
    demand(order in (8,9,10) and 1<=workers<=2,"orders")
    demand(N==128 and DEPTH==450 and 2**113*100**451*S<factorial(451),"trace tail")
    meta = provenance(CODE)
    tasks = [(folder,order,d) for d in FIELDS[:2 if order<10 else 1]]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        records = list(pool.map(sample,tasks))
    demand(meta["hashes"]==provenance(CODE)["hashes"],"code drift")
    rows = [r for r,_ in records]
    files = [p for _,paths in records for p in paths]
    files.extend([p.with_name("status.json") for p in files if p.with_name("status.json").exists()])
    return dict(**provenance(CODE,files),order=order,degree=DEPTH,workers=workers,N=N,
                center=CENTER.pair(),width=WIDTH.pair(),rows=rows,passed=True)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--order",type=int,required=True)
    cli.add_argument("--workers",type=int,default=2)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data = run(args.input.resolve(),args.order,args.workers)
    print(data["order"],[z["delta"] for z in data["rows"]])
    write(args.output,data)
