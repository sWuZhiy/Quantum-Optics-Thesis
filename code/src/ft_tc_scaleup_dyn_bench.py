"""Small periodic rings with and without nonzero Gaussian modes.

Compare the *same* N and h-dependent spin spectra to the stored full
spin-oscillator spectra. No thermodynamic spin input or fitted station
polynomial enters this benchmark.
"""
import argparse
import math
import os
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from scipy.special import logsumexp
from numpy.polynomial.legendre import leggauss

from ft_tc_scaleup_dyn import (EXPLICIT,LENGTHS,SOURCES,STRONG,determinant,
                               ring_states,spectral_table)
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified

# Extend the integration domain and separately refine the quadrature.
RULES = ((3.,48),(4.,48),(4.,76))
METHODS = ("static","gaussian")
OBS = ("Y","U")


def evaluate(blocks,length,beta,g,h):
    """At fixed field h, return log density, n/N and U/N in each model."""
    energies = np.concatenate([row[1] for row in blocks])
    logw = np.concatenate([math.log(row[0])-beta*row[1] for row in blocks])
    logz = logsumexp(logw)
    energy = np.exp(logw-logz)@energies
    p = (h/(4*g))**2
    # Divide by Z_cavity in the weight, restore it in the observables.
    common = (1/math.expm1(beta)-.5/beta)/length
    centered = np.array([logz-beta*length*p,p+common,p+common+energy/length])
    table = spectral_table(blocks,length,beta)
    explicit = max(EXPLICIT, int(beta*math.sqrt(2*max(1.,max_gap(table)))/(2*np.pi)))
    values,gap = determinant(table,beta,g,explicit=explicit)
    full = centered + values[[0,2,1]]/np.array([1,length,length])
    return np.stack((centered,full)),gap,explicit


def max_gap(table):
    return float(np.max(table[0]))


def temperatures(row):
    t = row["T"]
    return [t]+[t+s*row["fine"]["matches"][k]["tau"] for k in OBS for s in (-1,1)]


def combine(points,weights):
    """Reduce shape (nodes, temperatures, methods, 3) to Gibbs estimates."""
    z = np.array(points)
    logw = z[...,0]+np.log(weights[:,None,None])
    norm = logsumexp(logw,axis=0)
    probs = np.exp(logw-norm)
    average = np.einsum("ktm,ktmo->tmo",probs,z[...,1:])
    out = {}
    for j,name in enumerate(METHODS):
        vals = average[:,j,:]
        out[name] = dict(center=vals[0].tolist(),
                         Y=(vals[2]-vals[1]).tolist(),
                         U=(vals[4]-vals[3]).tolist())
    return out


def integrate(delta,length,rows,cut,order):
    nodes,weights = leggauss(order)
    grid = cut*(nodes+1)/2
    total = {k:[] for k in rows}
    settings = {k:[(1/t,row["g"]) for t in temperatures(row)] for k,row in rows.items()}
    gap,head = 1.,0
    for h in grid:
        blocks = ring_states(length,float(delta),h)
        for key,requests in settings.items():
            row = []
            for beta,g in requests:
                arr,trial,first = evaluate(blocks,length,beta,g,h)
                gap,head = min(gap,trial),max(head,first)
                row.append(arr)
            total[key].append(row)
    return dict(cut=cut,order=order,gap_min=float(gap),explicit_max=head,
                stations={k:combine(rows,weights) for k,rows in total.items()})


def reference(source):
    """Fine/coarse oscillator cutoff and matching windows of the archived run."""
    def values(record):
        y,_,u = record["center"]
        diff = {i:[record["matches"][i][k] for k in OBS] for i in OBS}
        return dict(center=[y,u],**diff)
    return dict(T=source["T"],g=source["g"],
                tau=[source["fine"]["matches"][k]["tau"] for k in OBS],
                fine=values(source["fine"]),coarse=values(source["coarse"]))


def error(v,w):
    return {k:(np.array(v[k])/np.array(w[k])-1).tolist() for k in ("center",*OBS)}


def metric(v,w):
    return float(np.max(np.abs(list(error(v,w).values()))))


def run(delta,labels,folder=STRONG):
    files = [folder/"worker"/(delta[2:]+"-"+lab)/"signal.json" for lab in labels]
    data = {lab:verified(path) for lab,path in zip(labels,files,strict=True)}
    cases = []
    for n in LENGTHS:
        rows = {k:next(z for z in a["rows"] if z["N"]==n) for k,a in data.items()}
        demand(all(a["delta"]==delta and a["station"]==k and a["fine"]["levels"]==30 and
                   a["coarse"]["levels"]==24 for k,a in rows.items()),"reference mismatch")
        rules = []
        for cut,order in RULES:
            print(delta,labels,n,cut,order,flush=True)
            rules.append(integrate(delta,n,rows,cut,order))
        sections = {}
        for k,row in rows.items():
            ref = reference(row)
            report = {}
            for method in METHODS:
                low,wide,high = [d["stations"][k][method] for d in rules]
                report[method] = dict(relative=error(high,ref["fine"]),
                                      domain_order_change=metric(low,wide),
                                      quadrature_change=metric(wide,high))
            sections[k] = dict(reference=ref,estimate=report,
                               reference_change=metric(ref["fine"],ref["coarse"]))
            print(n,k,[(m,report[m]["relative"]["center"],report[m]["relative"]["Y"],
                        report[m]["quadrature_change"]) for m in METHODS],flush=True)
        cases.append(dict(N=n,rules=rules,stations=sections))
    demand(min(d["gap_min"] for a in cases for d in a["rules"])>.35,"nonzero mode")
    demand(max(v["quadrature_change"] for a in cases for z in a["stations"].values()
               for v in z["estimate"].values())<1.e-4,"quadrature")
    return dict(**provenance((*SOURCES,"scaleup_dyn_bench"),files),passed=True,
                numpy=np.__version__,scipy=scipy.__version__,delta=delta,labels=labels,
                columns=OBS,cases=cases,scope="No Fock cutoff for the static or Gaussian model. "
                "The reference uses the thermal state of a 24/30-level projected oscillator. "
                "Y/U windows are fixed by matching the fine reference. Signed relative errors.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,default=STRONG)
    cli.add_argument("--delta",choices=("0.3985","0.3995"),default="0.3985")
    cli.add_argument("--labels",nargs="+",choices=("joint","P","Q"),default=["joint"])
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.delta,args.labels,args.input.resolve()))
