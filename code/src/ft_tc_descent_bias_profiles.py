"""Assemble the centroid potential and non-Gaussian quadrature data independently."""
import argparse
import os
from pathlib import Path
if __name__=="__main__":
    for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from numpy.polynomial import Chebyshev
from ft_tc_descent_bias import (MODULES, BOUND, LABELS, demand, coeffs, extrapolate,
    eigenblocks, spectral_table, ring_states, fluctuation, verified, provenance, write)
from ft_tc_return_mechanism_ring import Spectrum, MODULES as SOURCE2, trace

CODE = tuple(dict.fromkeys((*MODULES,*SOURCE2,"descent_bias_profiles")))
OUTPUT = BOUND.parents[2]/"2027-01-02-ft-tc-descent"/"bias"
XMAX = .16
GRID = XMAX*(1-np.cos(np.arange(11)*np.pi/10))/2
CASES = ((.39,.125),(.39,.150),(.38,.12),(.38,.15))


def package(s,t,aux,stop):
    r = s.arc(t)
    pressure = s.r0+s.poly(trace(s.table,t)[0])
    x = r["x"]
    m = pressure(x)
    demand(pressure.deriv(2)(x)<0 and m>pressure(0.),"positive root and stable origin")
    demand(s.check(t)<1e-10,"spectral pressure")
    demand(min(m-pressure(np.linspace(0.,XMAX,1001)))>-1e-13,"coexistence")
    g = r["g"]
    values = []
    grids = (stop//8,stop//4,stop//2,stop)
    for k in GRID:
        h = np.sqrt(k)
        table = spectral_table(ring_states(aux,s.d,h),aux,1/t)
        ell,v = fluctuation(table,t,g,48)
        levels = eigenblocks(aux,s.d,h)
        raw = np.array([coeffs(levels,aux,1/t,g,j) for j in grids])
        values.append(dict(x=k,ell=ell,v=v,raw=raw.tolist()))
    demand(abs(values[0]["raw"][-1][2])<1.e-12,"zero-field cubic vertex")
    return dict(delta=s.d,L=s.n,Nd=s.m,dynamic=aux,T=t,g=g,m=m,x=x,P=r["P"],P0=s.p0,
                R=pressure.coef.tolist(),grids=list(grids),nodes=values)


def unpack(item,coarse=False):
    y = np.array([[v["ell"],v["v"]] for v in item["nodes"]])
    a = np.array([v["raw"] for v in item["nodes"]]).transpose(1,0,2)
    b = extrapolate(*(a[:3] if coarse else a[-3:]))
    odd = b[1:,2]/np.sqrt(GRID[1:])
    # B3 is odd in h. All others are functions of x=h^2.
    obs = np.column_stack([y,b])
    keep = [0,1,2,3,5,6]
    fit = [Chebyshev.fit(GRID,obs[:,i],8) for i in keep]
    fit.insert(4,Chebyshev.fit(GRID[1:],odd,8))
    return Chebyshev(item["R"],domain=[0.,XMAX]),fit


def run():
    modes = BOUND.with_name("modes.json")
    doc = verified(modes)
    demand(doc["passed"],"previous calculation")
    items = []
    for d in (.39,.38):
        for length,aux,nodes,stop in ((8,6,16,64),(10,8,18,96),(12,8,22,128)):
            s = Spectrum(length,d,XMAX,nodes)
            for delta,t in CASES:
                if d!=delta:
                    continue
                u = package(s,t,aux,stop)
                if d==.39 and length==12:
                    a = next(k for k in doc["records"] if k["T"]==t and k["order"]==40)
                    demand(abs(u["P"]-a["P"])<1.e-9,"pressure reconstruction")
                print(d,t,length,u["P"]-u["P0"],flush=True)
                items.append(u)
    return dict(**provenance(CODE,[modes]),passed=True,records=items,threads=1,
                numpy=np.__version__,scipy=scipy.__version__,end=XMAX,columns=LABELS,
                scope="Finite auxiliary rings. Spectrum controls the static pressure, "
                      "time slices only enter non-Gaussian profiles.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
