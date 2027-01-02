"""Resolve the full finite-ring thermal response into low poles and all remaining terms."""
import argparse
from pathlib import Path
import os

if __name__=="__main__":
    for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.optimize import brentq
from ft_tc_threshold_gas_spectrum import source, RUN, demand, write
from ft_tc_threshold_gas_poles import CODE_POLES
from ft_tc_scaleup_field_activation import excitations, thermal_projection
from ft_tc_upper_join import verified


CODE_TRACE = CODE_POLES + ("scaleup_field_rings","scaleup_field_activation","upper_join","threshold_gas_trace")
TEMPERATURES = (.01,.02,.03,.04,.05,.06,.075,.1)


def classify(row):
    """Match two states at each momentum to the full spectrum in real symmetry blocks."""
    n,d,h = (row[k] for k in ("n","delta","h"))
    e,ux,w = excitations(n,h,d)
    b = -h*h*ux
    demand(np.all(w==w.astype(int)) and np.sum(w)==2**n-1,"complete dimension")
    count = np.array([w*0,w*0,w],dtype=int)
    err = np.zeros(2)
    for j,(en,field) in enumerate(zip(row["energies"],row["B"],strict=True)):
        for s in (0,1):
            m = 1 if j==0 or 2*j==n else 2
            for _ in range(m):
                dist = np.abs(e-en[s])
                dist[count[2]==0] = np.inf
                i = np.argmin(dist)
                err = np.maximum(err,[dist[i],abs(b[i]-field[s])])
                count[s,i] += 1
                count[2,i] -= 1
    demand(max(err)<1.e-9 and np.all(count>=0) and np.all(count.sum(axis=1)[:2]==n),
           "spectrum and gradients")
    sets = []
    for group in count:
        mask = group>0
        sets.append((e[mask],b[mask],group[mask]))
    # Normal branch, independently enumerated in the classical binary basis.
    walls = [(a^(((a<<1)%(1<<n))+(a>>(n-1)))).bit_count() for a in range(1,1<<n)]
    normal = np.array(walls)*.4+d*np.array([a.bit_count() for a in range(1,1<<n)])
    demand(abs(normal.min()-(.8+d))<1e-12,"normal gap")
    return (e,ux,w),sets,normal,err


def logratio(u):
    """1-log(1+u)/u with a smooth extension at zero; keep the O(u) term."""
    if u<1.e-4:
        return u*(.5+u*(-1/3+u*(.25+u*(-.2+u/6))))
    return 1-np.log1p(u)/u


def resolved(t,L,sets,normal):
    # Each group also gets its own exponent, so its logarithm is retained
    # even when exp(-gap/T) itself is smaller than a binary64 subnormal.
    gap = sets[0][0].min()
    y = np.exp(-gap/t)
    groups = []
    for e,b,w in sets:
        pole = np.min(e)
        a = w*np.exp(-(e-pole)/t)
        q = a@(b-L*t)
        weight = np.exp(-(pole-gap)/t)
        groups.append(dict(gap=pole,states=int(np.sum(w)),b=weight*(a@b),s=weight*a.sum(),
                           response=weight*q,sign=int(np.sign(q)),
                           log10_abs_scaled=np.log10(abs(q))-(pole-gap)/(t*np.log(10.))))
    slope = sum(u["b"] for u in groups)
    total = sum(u["s"] for u in groups)
    norm = np.exp(-(normal-gap)/t).sum()
    base = L*t*norm*(1-logratio(y*norm))
    u = y*total
    disconnect = -slope*u/(1+u)+L*t*total*logratio(u)
    quadratic = -slope*u+L*t*total*u/2
    exact = sum(z["response"] for z in groups)+disconnect+base
    demand(0<=u<.5 and abs(disconnect-quadratic)<=(abs(slope)+L*t*total)*u*u+1e-16,
           "normalization expansion")
    return dict(T=t,normal=base,groups=groups,normalization=disconnect,quadratic=quadratic,
                residual=disconnect-quadratic,scaled_excited_partition=u,full=exact)


def compare(row):
    n,d,h,kappa = (row[k] for k in ("n","delta","h","kappa"))
    ordered,sets,normal,errors = classify(row)
    basis = (normal,0*normal,np.ones_like(normal))
    gap = min(ordered[0])
    L = 1-kappa

    def response(t):
        p,px,pt,pxt = thermal_projection(t,gap,ordered)-thermal_projection(t,gap,basis)
        value = h*h*px-L*p
        return value,gap*value+t*t*(h*h*pxt-L*pt)

    temps = list(TEMPERATURES)
    peak = None
    if response(.000001)[1]>0 and response(.1)[1]<0:
        t = brentq(lambda x:response(x)[1],.000001,.1,xtol=1e-17)
        z = response(t)[0]
        demand(z>0,"positive local peak")
        peak = dict(T=t,log10_linear_height=np.log10(z/(n*kappa))-gap/(t*np.log(10.)))
        temps.insert(0,t)
    results = []
    mismatch = []
    for t in temps:
        rec = resolved(t,L,sets,normal)
        mismatch.append(abs(rec["full"]-response(t)[0]))
        results.append(rec)
    demand(max(mismatch)<1e-12,"independent full trace")
    return dict(n=n,delta=d,h=h,kappa=kappa,match_energy=errors[0],match_field=errors[1],
                projection_error=max(mismatch),linear_peak=peak,temperatures=results)


def run(path):
    info = source(CODE_TRACE,[path])
    doc = verified(path)
    demand(doc["passed"],"poles")
    rows = []
    for x in doc["rows"]:
        if x["n"] in (10,12,14):
            entry = compare(x)
            print(entry["delta"],entry["n"],entry["linear_peak"],flush=True)
            rows.append(entry)
    demand(len(rows)==9 and info==source(CODE_TRACE,[path]),"coverage or drift")
    return dict(**info,passed=True,rows=rows,
                scope="Complete finite-ring first variation. Higher levels include all states outside the two lowest per k.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--poles",type=Path,default=RUN/"poles.json")
    parser.add_argument("--output",required=True,type=Path)
    args = parser.parse_args()
    write(args.output,run(args.poles))
