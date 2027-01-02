"""Common but unknown gain across both sizes at each temperature. Same physical gate."""
import argparse
from functools import lru_cache
from pathlib import Path
import numpy as np
import scipy
import ft_tc_descent_accuracy as a

SAVED = a.BASE.parent/"accuracy/pairs.json"
CODE = (*a.CODE,"descent_accuracy","descent_shared")
# The design is chosen in a pilot, not optimized over all dimensions and readouts.
PLANS = [(100,125,.48,.165,.001,1.),
         (100,135,.50,.165,.001,1.),
         (85,170,.5,.165,.001,.5),
         (90,160,.52,.165,.001,.5),
         (95,160,.53,.165,.001,.5),
         (75,175,.49,.165,.001,.5),
         (75,175,.49,.15,.001,.5),
         (70,190,.49,.165,.001,.5),
         (70,250,.54,.165,.001,.5),
         (60,275,.52,.165,.001,.5),
         (50,400,.52,.165,.001,1/3),
         (50,400,.52,.165,.001,.5),
         (50,600,.54,.165,.001,.5),
         (50,600,.54,.165,.0005,.2)]


def interval(unscaled,n,k,g):
    if not (0<n<k and 0<g<1):
        raise ValueError("invalid size pair or gain")
    small,large = np.asarray(unscaled)
    p = (k*large-n*small[::-1])/(k-n)
    a.demand(0<g<1 and 0<n<k and 0<p[0]<=p[1],"positive interval")
    return p*np.array([(1-g)**2,(1+g)**2])


def run():
    inputs = [*a.SOURCE,*a.FILES,a.ANCHOR,a.TIGHT,SAVED]
    info = a.provenance(CODE,inputs)
    parent = a.verified(SAVED)
    p0 = [float(x) for x in parent["P0"]]
    thermal = {p["T"]:p["thermal"] for q in parent["trials"] for p in q["pair"]}
    rows = {r["T"]:r for f in a.FILES[:2] for r in a.verified(f)["records"]
            if r["L"]==12 and r["delta"]==.38}
    cal = {r["T"]:r for r in a.verified(a.ANCHOR)["records"] if r["delta"]==.38}
    fetch = a.inputs()

    @lru_cache(maxsize=60)
    def data(t,n):
        return a.prepare(rows[t],n,cal[t],fetch(rows[t]))

    out = []
    for nn,kk,ratio,late,g,rel in PLANS:
        n,k = 10000*nn,10000*kk
        z = np.array([(1-g)**2,(1+g)**2])
        pair = []
        for t in (.12,late):
            gate = ratio*np.sqrt(rows[t]["P0"])
            cases = [data(t,i) for i in (n,k)]
            # With fixed gain gamma the physical gate is gate/gamma.
            # edge() returns an observed bound. Undo its extremal gain *before*
            # taking the difference between sizes to avoid spurious amplification.
            edges = np.array([[a.edge(v,gate,g,s,b["error"]) for s in (-1,1)]
                              for v,b in cases])
            true = edges/z
            obs = interval(true,n,k,g)
            slack = a.accuracy_bounds(thermal[t],p0,obs,rel)-.5*(p0[1]-p0[0])
            # score_bounds works in endpoint-scaled coordinates. Undoing the
            # lower scale and then reapplying the common gain costs at most z1/z0.
            plan = a.score_bounds(cases,gate,edges,slack*z[0]/z[1],n,k,g)
            pair.append(dict(T=t,gate=gate,thermal=thermal[t],unscaled=true.tolist(),
                             scaled=edges.tolist(),measured=obs.tolist(),margin=slack,
                             error=[b["error"] for _,b in cases],plan=plan))
        total = (sum(p["plan"]["cost"] for p in pair) if all(p["plan"] for p in pair)
                 else None)
        print(nn,kk,ratio,late,g,rel,total,flush=True)
        out.append(dict(N=n,K=k,ratio=ratio,late=late,gain=g,relative=rel,total=total,pair=pair))
    a.demand(info==a.provenance(CODE,inputs),"source drift")
    return dict(**info,passed=True,delta=.38,P0=parent["P0"],drift=a.OFFSET,
                one_sided=a.FAIL,trials=out,numpy=np.__version__,scipy=scipy.__version__,
                scope="Same gain for every draw at both sizes for each temperature. "
                      "Conditional floating point comparison, not a universal size limit.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    a.write(cli.parse_args().output,run())
