"""Separate skew, determinant and quadrature contributions to the median bias."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from ft_tc_return_size_modes import (BOUND, CODE, data, make_profile, distribution,
                                     demand, provenance, verified, write)

MODES = BOUND.with_name("modes.json")


def asymptotic(profile):
    """First-order median coefficient within the Gaussian approximation."""
    t,m,x,p,l,v,_ = profile
    y = np.sqrt(x*m)
    dx,ddx = 2*y/m,2/m
    # The well action is (y^2 - p(y^2/m))/T.
    a = -p.deriv(2)(x)*dx*dx/t
    b = -(p.deriv(3)(x)*dx**3+3*p.deriv(2)(x)*dx*ddx)/t
    s = 1/a
    w = v(x)
    h = s+w
    gain = s*l.deriv()(x)*dx
    skew = -b*s*s*(2*s+3*w)/(6*h)
    blur = -s*v.deriv()(x)*dx/(2*h)
    coeff = 2*y*np.array([gain,skew,blur])
    demand(a>0 and b>0 and w>0 and coeff.sum()<0,"bias direction")
    return dict(s=float(s),v=float(w),A2=float(a),A3=float(b),K=float(coeff.sum()),
                determinant=float(coeff[0]),skew=float(coeff[1]),blur=float(coeff[2]),
                static_K=float(-2*y*b*s*s/3))


def shots(profile,n,lower,upper,fail):
    """Gaussian diagnostic for a sample median in a given interval."""
    above,_ = distribution(profile,n,36,.40)
    gate = above(.04)
    out = []
    for at,side in ((lower,1),(upper,-1)):
        top = above(np.sqrt(at))
        pos,neg = (top,gate-top) if side>0 else (gate-top,top)
        demand(0<=neg<pos, "median bracket")
        rate = (np.sqrt(pos)-np.sqrt(neg))**2
        out.append(int(np.ceil(np.log(fail)/np.log(1-rate))))
    return max(out)


def pair(profile,model,point,twice):
    """An extrapolation budget for ideal independent preparations at two sizes."""
    n = point["N"]
    demand(twice["N"]==2*n, "doubling")
    r = 2*twice["median"]-point["median"]
    shift = r-model["P"]
    # If each empirical median is within 1/3 of the available clearance,
    # then the sign of 2*median(2N)-median(N)-P0 cannot change.
    p0 = point["median"]-point["med_excess"]
    observed = r-p0
    lift = model["P"]-p0
    match = observed*lift>0
    record = dict(N=n,predicted=r,increment=observed,bias=shift,sign_consistent=match)
    if match:
        tol = abs(observed)*.32
        record["tolerance"] = tol
        record["shots"] = [shots(profile,v["N"],v["median"]-tol,v["median"]+tol,.00125)
                           for v in (point,twice)]
    return record


def run():
    doc = verified(MODES)
    demand(doc["passed"],"profiles")
    results = []
    x,raw = data(12,10,(.125,.15))
    for t,dp,dyn in raw:
        row, = [v for v in doc["records"] if v["T"]==t and v["L"]==12 and
                v["dynamic"] and v["order"]==24]
        profile,meta = make_profile(x,t,dp,dyn,12,32,True)
        demand(abs(meta["P"]-row["P"])<1e-12, "profile replay")
        asym = asymptotic(profile)
        check = row["rows"][-1]
        relative = check["bias"]*check["N"]/asym["K"]-1
        demand(abs(relative)<.001, "asymptotic check")
        pairs = [pair(profile,row,l,r) for l in row["rows"] for r in row["rows"]
                 if r["N"]==2*l["N"]]
        results.append(dict(T=t,asymptotic=asym,relative=relative,doubled=pairs))
        print(t,asym,relative,flush=True)
    return dict(**provenance((*CODE,"return_size_bias"),[MODES]),passed=True,
                numpy=np.__version__,scipy=scipy.__version__,threads=1,records=results,
                scope="Leading coefficient of the Gaussian diagnostic. No rigorous bias or budget.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    path = parser.parse_args().output
    demand(not path.exists(), "output exists")
    write(path,run())
