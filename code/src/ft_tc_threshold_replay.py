"""Replay the stored support tests and compare all finite omitted-weight estimates."""
import argparse
from fractions import Fraction as Q
from pathlib import Path
import json
import numpy as np
from ft_tc_threshold_witness import (CODE as WC,checks,POS,NEG,demand,write,provenance)
from ft_tc_threshold_corridor import replay,MAIN,OUT
from ft_tc_threshold_cone import CODE as EC, replay as test_cone
from ft_tc_threshold_residual import CODE as RC
from ft_tc_global_report import ROOT,sha

CODE=tuple(dict.fromkeys((*WC,*EC,*RC,"threshold_replay")))
SUP={**POS,"slope":25}


def moments():
    """Rational lower sums for integrals of y^j exp(-5 y^2/16)/pi."""
    m=32
    right=[(1-Q(5,16)*Q(i*4,m)**2/512)**512 for i in range(1,m+1)]
    a,b=[sum(Q(i*4,m)**j*w for i,w in enumerate(right))*Q(4,m)*Q(7,22)
         for j in (0,2)]
    demand(a>Q(48,100) and b>Q(67,100),"moment margin")
    demand(Q(18,100)*Q(67,100)/5>Q(24,1000),"derivative margin")
    return [int(v*10**8) for v in (a,b)]


def run():
    keys=["transfer/corridor","transfer/witness","band/cone","band/residual"]
    files=[OUT/(k+".json") for k in keys]
    docs=[json.loads(w.read_bytes()) for w in files]
    for d in docs:
        demand(d["passed"] and all(sha(ROOT/u)==h for u,h in d["hashes"].items()),"provenance")
    paths=files+[f.with_suffix(".npz") for f in files[:3]]
    info=provenance(CODE,paths)
    a,b,c,d=docs
    demand(replay(np.load(paths[4]))==a["partitions"],"continuous comparison")
    witness=np.load(paths[5])
    prob=[]
    for i,r in enumerate(b["positive"]):
        u={k:witness[str(i)+k] for k in POS}
        demand(checks(u,POS)==r["proof"],"positive witness")
        prob.append(checks(u,SUP))
        for q in r["drifts"].values():
            demand(all(q[k]<SUP[k]*1.e-9 for k in SUP),"positive sensitivity")
    demand(checks(witness,NEG)==b["upper"]["proof"],"negative witness")
    for q in b["upper"]["drifts"].values():
        demand(all(q[k]<NEG[k]*1.e-9 for k in NEG),"negative sensitivity")
    cone=np.load(paths[6])
    g=c["grids"][-1]
    demand(test_cone({k:cone[k] for k in g["proof"]})==g["proof"],"cone")
    h=[s["budgets"][-1] for r in d["records"] for s in r["rows"]]
    demand(all(s["t"]==.09 and s["derivative"]<.02 and s["pressure"]<.1
               for s in h),"finite residual check")
    first,second=moments()
    demand(info==provenance(CODE,paths),"input drift")
    return dict(**info,passed=True,moments_lower_1e8=[first,second],
            stronger_budget=SUP,stronger_proofs=prob,fields_sampled=len(h),
            scope="Integer proof replay. Empirical drifts and finite spectra cannot certify "
            "the unknown physical infinite-chain errors.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
