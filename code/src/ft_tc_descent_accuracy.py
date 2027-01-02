"""Two-size quadrature medians: separate sign, amplitude accuracy and preparation cost."""
import os
if __name__=="__main__":
    for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","OMP_NUM_THREADS"):
        os.environ[k] = "1"

import argparse
from pathlib import Path
from functools import lru_cache
import numpy as np
import scipy
from ft_tc_descent_check_calibrated import (OFFSET, BASE, LIMIT, GAIN, MODULES, ANCHOR,
    FILES, SOURCE, prepare, verified, edge, events, inputs, provenance, write, demand)
from ft_tc_descent_field import (SET, FIELD, Family, Section, evaluate, pt, box, scaled)

TIGHT = BASE.parent/"vote/detail.json"
CODE = tuple(dict.fromkeys((*SET,*MODULES,"descent_check_calibrated","descent_accuracy")))
FAIL = .00125


def score_bounds(sizes,gate,errors,margin,n,k,gain):
    """Enclose both medians with high probability, for the requested total deviation."""
    if margin<=0:
        return None
    best = None
    # The sum of statistical radii after extrapolation is 99% of the slack.
    for per in (.20,.25,.30,.35,.40,.45,.50,.55,.60,.65,.70,.75,.80):
        proof = []
        for (v,item),edges,weight in zip(sizes,errors,(n,k),strict=True):
            slack = min(.00015,.99*margin*(k-n)*(per if weight==n else 1-per)/weight)
            tests = []
            for sign,b in zip((-1,1),edges,strict=True):
                cut = np.sqrt(b+sign*slack)
                l,u = events(v,cut,gate,sign,gain)
                l -= item["error"]
                u += item["error"]
                demand(l>u>0,"median cut")
                rate = (np.sqrt(l)-np.sqrt(u))**2
                shots = int(np.ceil(np.log(FAIL)/np.log1p(-rate)))
                tests.append(dict(sign=sign,cut=cut,good=l,bad=u,shots=shots))
            proof.append(dict(tests=tests,shots=max(r["shots"] for r in tests),radius=slack))
        total = sum(p["shots"] for p in proof)
        if best is None or total<best["cost"]:
            best = dict(cost=total,share=per,measurements=proof)
    return best


def accuracy_bounds(pivot,P0,channel,relative):
    """The thermal readout P and P0 are shared between measurement and target."""
    l,h = (float(v) for v in pivot)
    b0,b1 = P0
    lower,upper = channel
    # |m_ext-P| < r |P-P0| for every admissible P,P0.
    if l>b1:
        return min(lower-h+relative*(h-b1),l+relative*(l-b1)-upper)
    demand(h<b0,"true sign unresolved")
    return min(lower-h+relative*(b0-h),l+relative*(b0-l)-upper)


# Selected from a pilot, in units of 10000 spins. Keep the unhelpful settings too.
PLANS = [(70,140,.5,.165,0.,[.5,1.]),
         (85,170,.5,.165,.001,[.5,1.]),
         (80,140,.44,.165,.001,[.75,1.]),
         (60,175,.42,.165,.001,[.5,.75]),
         (70,250,.54,.165,.001,[.5,1.]),
         (60,275,.52,.165,.001,[.4,.5]),
         (50,400,.52,.15,.001,[1/3,.5]),
         (50,600,.54,.15,.001,[.30,1/3,.5]),
         (50,600,.54,.165,.001,[1/3,.5]),
         (80,175,.50,.165,.0005,[.5,.75]),
         (90,350,.62,.165,.0005,[.25,1/3]),
         (50,600,.54,.15,.0005,[.2,.25]),
         (50,600,.54,.165,.0005,[.2,.25]),
         (110,140,.54,.165,0.,[.5]),
         (140,800,.70,.15,0.,[.10,.15])]


def run():
    first = Family()
    files = [*SOURCE,*FILES,ANCHOR,TIGHT,FIELD/"cover.json",*first.files]
    info = provenance(CODE,files)
    demand(verified(FIELD/"cover.json")["passed"],"global field")
    platform = verified(TIGHT)["cold"]["P0"]
    p0 = list(map(float,platform))
    rows = {r["T"]:r for f in FILES[:2] for r in verified(f)["records"]
            if r["L"]==12 and r["delta"]==.38}
    cal = {v["T"]:v for v in verified(ANCHOR)["records"] if v["delta"]==.38}
    fetch = inputs()
    thermal = {}
    for t in (.12,.15,.165):
        theory = evaluate(Section(first,pt(".38")).on(pt(str(t))))["P"]
        thermal[t] = theory.pair()
        demand(box(cal[t]["P0"]).lo<=scaled(platform[0])<scaled(platform[1])<=box(cal[t]["P0"]).hi,
               "reference consistency")

    @lru_cache(maxsize=48)
    def data(t,n):
        return prepare(rows[t],n,cal[t],fetch(rows[t]))

    out = []
    for j,l,r,t2,gain,targets in PLANS:
        n,k = j*10000,l*10000
        pair = []
        for temp in (.12,t2):
            gate = r*np.sqrt(rows[temp]["P0"])
            case = [data(temp,i) for i in (n,k)]
            tests = [[float(edge(v,gate,gain,sign,meta["error"])) for sign in (-1,1)]
                     for v,meta in case]
            small,large = map(np.array,tests)
            p = (k*large-n*small[::-1])/(k-n)
            heat = (p-np.array(p0[::-1])).tolist()
            scans = []
            for relative in targets:
                m = accuracy_bounds(thermal[temp],p0,p,relative)-.5*(p0[1]-p0[0])
                a = score_bounds(case,gate,tests,m,n,k,gain)
                scans.append(dict(relative=relative,margin=m,plan=a))
            pair.append(dict(T=temp,gate=gate,errors=[q for v,q in case],intervals=tests,
                             measured=p.tolist(),heat=heat,thermal=thermal[temp],midpoint=sum(p0)*.5,levels=scans))
        total = []
        for a,b in zip(*(p["levels"] for p in pair),strict=True):
            plans = [a["plan"],b["plan"]]
            total.append(sum(r["cost"] for r in plans) if all(plans) else None)
        print(n,k,r,t2,gain,targets,total,flush=True)
        out.append(dict(N=n,K=k,ratio=r,late=t2,gain=gain,total=total,pair=pair))
    demand(info==provenance(CODE,files),"source drift")
    return dict(**info,passed=True,delta=.38,P0=platform,drift=OFFSET,one_sided=FAIL,
                trials=out,numpy=np.__version__,scipy=scipy.__version__,threads=1,
                scope="Conditional non-Gaussian comparison, with a common baseline. "
                      "No directed rounding on finite-size laws. Plans selected from a pilot.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    write(ap.parse_args().output,run())
