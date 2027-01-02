"""Small quantum-ring tests at the actual decision windows of two proposed protocols."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for k in ("MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS","OPENBLAS_NUM_THREADS"):
        os.environ[k]="1"

import numpy as np
import scipy
from ft_tc_descent_bias import (MODULES,safe_spectrum,crystal,roots_legendre,both,verified,
                                provenance,write,demand,extrapolate)
from ft_tc_descent_bias_profiles import OUTPUT


def direct(n,t,g,cut,edges):
    vec = safe_spectrum(n,.38,g,cut,verbose=False)
    rho = vec.trace(vec.probabilities(t))
    nodes,weights = roots_legendre(48)
    x = edges[:,None]*np.sqrt(2*n)*nodes
    psi = np.empty((cut,len(edges),len(nodes)))
    psi[0] = np.exp(-.5*x*x)*np.pi**(-.25)
    psi[1] = psi[0]*np.sqrt(2.)*x
    for k in range(2,cut):
        psi[k] = (np.sqrt(2)*x*psi[k-1]-np.sqrt(k-1)*psi[k-2])/np.sqrt(k)
    states = psi.reshape(cut,-1)
    density = (states*(rho@states)).sum(axis=0).reshape(x.shape)
    return 1-(density@weights)*edges*np.sqrt(2*n)


def prediction(n,t,g,edges):
    nodes,weights = roots_legendre(36)
    h = (nodes+1)*2.
    records = [crystal(n,.38,t,g,v,(8,16,32,64)) for v in h]
    logz,var,raw = zip(*records)
    p = np.exp(logz-np.max(logz))*weights
    coeff = np.array(raw).transpose(1,2,0)
    def integral(a):
        tail = both(h/(4*g),np.sqrt(np.array(var)/n),edges[:,None],a,n)
        return (tail@p)/(p@(1+a[0]/n))
    return [integral(a) for a in (np.zeros_like(coeff[0]),extrapolate(*coeff[:3]),
                                  extrapolate(*coeff[1:]))]


def thresholds(centers,gate,eps,gain):
    grid = []
    for p in centers:
        for side in (-1,1):
            # The good and bad votes share these two edges.
            factor = 1+side*gain
            grid.append([gate/(1-side*gain),np.sqrt(p+side*eps)/factor])
    return np.array(grid).ravel()


def gaps(prob,ref):
    d = (prob-ref).reshape(-1,2)
    return float(max(abs(d[:,1]).max(),abs(d[:,0]-d[:,1]).max()))


def run():
    files = [OUTPUT/k for k in ("profiles.json","late.json","readout.json","small.json")]
    a,b,r,s = map(verified,files)
    sources = {k["T"]:k for k in a["records"]+b["records"] if k["delta"]==.38 and k["L"]==12}
    results = []
    for t in (.12,.15,.165):
        g = sources[t]["g"]
        windows = []
        if t!=.15:
            series = next(v for v in s["records"] if v["T"]==t)
            row = next(v for v in series["rows"] if v["N"]==850000)
            check = next(v for v in series["checks"] if v["N"]==850000)
            windows.append((row,check["gain"][-1]))
        if t!=.165:
            series = next(v for v in r["records"] if v["delta"]==.38 and v["T"]==t)
            check = next(v for v in series["compare"] if v["N"]==1500000)
            windows.append((check["grid"][2],check["gain"][-1]))
        x = np.vstack([thresholds([row[k]["median"] for k in ("low","high")],row["gate"],
                                  z["epsilon"],z["gain"]) for row,z in windows]).ravel()
        for n in (4,8):
            z20,z28 = (direct(n,t,g,cut,x) for cut in (20,28))
            gauss,coarse,fine = prediction(n,t,g,x)
            change = gaps(z20,z28)
            demand(change<1.e-7,"Fock cutoff")
            checks = []
            for j,(row,z) in enumerate(windows):
                u = slice(8*j,8*(j+1))
                item = dict(pair_base=row["N"],radius=z["robust_radius"]/2,
                            gaussian=gaps(gauss[u],z28[u]),corrected=gaps(fine[u],z28[u]),
                            time=gaps(fine[u],coarse[u]))
                checks.append(item)
                print(t,n,item,flush=True)
            results.append(dict(T=t,N=n,g=g,cut=change,checks=checks,edges=x.tolist(),
                                fock=z28.tolist(),corrected=fine.tolist(),gaussian=gauss.tolist()))
    return dict(**provenance((*MODULES,"descent_bias_profiles","descent_bias_prob"),files),
                passed=True,numpy=np.__version__,scipy=scipy.__version__,threads=1,
                records=results,scope="Window stress test using the same finite spin length in "
                "both predictors and direct Fock calculation. No error transfer in N.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
