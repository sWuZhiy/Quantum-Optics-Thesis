"""Direct product-basis spin traces at the reference field, without translation sectors."""
import argparse
import os
from pathlib import Path
if __name__ == "__main__":
    for name in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[name] = "1"

import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.linalg import eigh
from scipy.special import logsumexp
from ft_tc_return_mechanism_ring import Spectrum, MODULES, demand, write, provenance


def check(n,d):
    basis = np.arange(1<<n)
    mask = 1<<np.arange(n)
    spins = 2*((basis[:,None]&mask)>0).astype(float)-1
    zz = (spins*np.roll(spins,1,axis=1)).sum(axis=1)
    diag = -.2*zz+.5*d*spins.sum(axis=1)
    xx = np.zeros((1<<n,1<<n))
    xx[basis[:,None],basis[:,None]^mask] = 1.
    demand(np.array_equal(xx,xx.T) and np.all(xx.sum(axis=1)==n),"spin flips")
    panel = Spectrum(n,d,.05,16)
    rows = []
    for t in (.136,.1362,.1418,.142):
        norm = logsumexp(-diag/t)

        def solve(h,full=False):
            hamiltonian = np.diag(diag)+(.5*h)*xx
            if full:
                e,v = eigh(hamiltonian,driver="evd")
                w = np.exp(-e/t-logsumexp(-e/t))
                mx = np.dot(w,np.sum(v*(xx@v),axis=0))/n
                return float(mx)
            e = eigh(hamiltonian,eigvals_only=True,driver="evd")
            return float((logsumexp(-e/t)-norm)*t/n)

        hb = brentq(lambda h:solve(h)-panel.p0,0.,np.sqrt(.034),xtol=1e-15)
        deficit = solve(hb)-panel.p0
        mx = solve(hb,True)
        fd = -2*(solve(hb+1e-5)-solve(hb-1e-5))/(2e-5)
        marker = -hb*mx/4-panel.p0
        # Compare only after solving the pressure equation and measuring X.
        a = panel.arc(t)
        alpha = solve(.001)/1e-6
        demand(abs(deficit)<1e-13 and abs(mx-fd)<1e-9,"reference magnetization")
        demand(abs(-hb*(mx-fd)/4)<abs(marker)/100,"finite difference resolution")
        demand(panel.p0/hb**2>alpha,"small-field comparison")
        demand(marker*a["H"]>0 and a["H"]*(a["x"]-hb**2)>0,"sign disagreement")
        demand((marker>0)==(t<.14),"window sign")
        rows.append(dict(T=t,hb=hb,mx=mx,fd=fd,defect=deficit,marker=marker,
                         gain=a["H"],x_coex=a["x"],slope_probe=alpha))
    return dict(n=n,delta=d,P0=panel.p0,rows=rows)


def run():
    info = provenance((*MODULES,"return_magnet"))
    rows = [check(n,d) for n in (6,8) for d in (.39,.395)]
    for r in rows:
        print(r["n"],r["delta"],[z["marker"] for z in r["rows"]])
    return dict(**info,passed=True,rows=rows,numpy=np.__version__,scipy=scipy.__version__,
                scope="Finite spin-only numerical check at four temperatures. No photon sampling.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
