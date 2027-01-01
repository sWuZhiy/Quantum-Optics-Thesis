"""Intersect every valid consecutive-ring elimination before the next step."""
import argparse
from pathlib import Path

from ft_tc_enclosure import I, ONE, S, ZERO
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_coeff import _known
from ft_tc_scale_field import N, dot, point, power, provenance, roots, weights
from ft_tc_scale_series import intersect
from ft_tc_strong_moments import CENTER, WIDTH, CODE, DEPTH, load


def spectrum(beta,d,tables,order):
    demand(6*S<=beta.lo<=beta.hi<=20*S,"beta")
    a,b = [(beta*(point(".2")+q*d/2)).exp() for q in (1,-1)]
    gap = ((a-b)*(a-b)+4*(-2*beta/5).exp()).sqrt()
    lam = (a+b+gap)/2
    rho = (a+b-gap)/(2*lam)
    demand(0<rho.lo<=rho.hi<S,"isolated root")
    y = {}
    for n,table in tables.items():
        line = table[-1]
        for k in range(DEPTH,0,-1):
            line = [v+beta*w/k for v,w in zip(table[k-1],line,strict=True)]
        norm = power(lam,n)
        values = [(u+I(-1,1))/norm for u in line]
        demand(not (values[0]-1-power(rho,n)).sign(),"classical partition")
        y[n] = values

    p,q,log=[ONE],[rho],[ZERO]
    for k in range(1,order+1):
        use=tuple(n for n in sorted(y) if n>k)
        coeff=[(y[n][k]-_known(p,n)-_known(q,n))/n for n in use]
        estimates=[]
        for n,l,u in zip(use,coeff,coeff[1:]):
            estimates.append(((u-rho*l)/(1-rho),(l-u)/(power(rho,n-1)*(1-rho))))
        pk,qk=estimates[0]
        for pk1,qk1 in estimates[1:]:
            pk,qk=intersect(pk,pk1),intersect(qk,qk1)
        p.append(pk)
        q.append(qk)
        log.append(p[k]-sum((i*log[i]*p[k-i] for i in range(1,k)),ZERO)/k)
    return [-v/beta for v in log[1:]]


def run(folder):
    files = {n:folder/"worker"/f"3985-{n}"/"trace.json" for n in range(9,13)}
    order=10
    label="0.3985"
    tables={n:load(f,label,n,min(order,n-1)) for n,f in files.items()}
    nodes=roots(N)
    basis=list(zip(*(weights(z) for z in nodes)))
    items=[spectrum(CENTER+WIDTH*z,point(label),tables,order) for z in nodes]
    curves=[[(dot(a,b)*(1 if i==0 else 2)/N).pair()
             for i,a in enumerate(basis)] for b in zip(*items)]
    paths=list(files.values())
    paths.extend([p.with_name("status.json") for p in files.values() if p.with_name("status.json").exists()])
    return dict(**provenance((*CODE,"scale_series","strong_conditioned"),paths),
                order=order,degree=DEPTH,N=N,center=CENTER.pair(),width=WIDTH.pair(),
                rows=[dict(delta=label,curves=curves)],rings=list(files),passed=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
