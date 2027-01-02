"""Integer isolation of two uniform spectral poles and interval oscillator strengths."""
import argparse
from copy import copy
from math import lcm
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from ft_tc_upper_join import verified
from ft_tc_threshold_gas_spectrum import (source, RUN, REF_H, REF_D, F, write, demand,
                                          shifted, symmetric, SIZES)
from ft_tc_threshold_gas_zero import HRAD
from ft_tc_threshold_gas_turn import ball, CODE_TURN


CODE_LINE = CODE_TURN+("threshold_gas_intensity",)
RHO = F("1e-12")
MOMENT = F("1e-8")


def fourth(n):
    """E3(invariant) > threshold by interlacing after removing the all-down orbit."""
    block = copy(symmetric(n))
    t = F("-.065") if n==10 else F("-.280")
    for name in ("m","walls","up","root"):
        setattr(block,name,getattr(block,name)[1:])
    block.a = block.a[1:,1:]
    block.v = block.v[1:,1:]
    _,vec = np.linalg.eigh(block.ham(REF_D,REF_H))
    cert = shifted(block,REF_D,REF_H,t,vec[:,:2],F(".002"))
    return t,cert


def lines(n,d,h,t):
    block = symmetric(n)
    _,vs = np.linalg.eigh(block.ham(d,h))
    den = lcm(5,d.denominator,2*h.denominator)
    diag = [w*2*(den//5)+z*int(d*den) for w,z in zip(block.walls,block.up)]
    off = int(h*den/2)

    def dot(x,y):
        return sum(i*j*k for i,j,k in zip(x,y,block.m))

    def flip(v):
        return [sum(a*v[j] for j,a in row) for row in block.links]

    vectors = []
    norms = []
    spectrum = []
    for j in range(3):
        v = [round(float(w)*10**18) for w in vs[:,j]/block.root]
        hv = [a*b-off*c for a,b,c in zip(diag,v,flip(v))]
        norm = dot(v,v)
        mean = dot(v,hv)
        r = [a*norm-b*mean for a,b in zip(hv,v)]
        demand(dot(r,r)*RHO.denominator**2 < norm**3*den**2,"spectral residual")
        vectors.append(v)
        norms.append(norm)
        spectrum.append(F(mean,norm*den))
    lb = t-n*(abs(h-REF_H)/2+abs(d-REF_D))
    e0,e1,e2 = spectrum
    demand(min(e1-e0,e2-e1,lb-e2)>F(".101"),"uniform levels")
    # All levels, static moments and weights below refer to h0 in h +/- HRAD.
    # Normalized vector errors <= 2*(rho+2||V||*HRAD)/.1 < 2.1e-11.
    angles = F("2.1e-11")
    demand(2*(RHO+n*HRAD)<angles*F(".1") and 6*6**2*angles<MOMENT,"moment budget")
    levels = [ball(e-e0,3*RHO) for e in (e1,e2)]
    bind = ball(2*e1-e0-e2,5*RHO)
    demand(bind.lo>0,"pair test")
    output = {}
    for name,op in (("X",flip),("Z",lambda v:[(2*j-n)*a for j,a in zip(block.up,v)])):
        src = op(vectors[0])
        mean = F(dot(vectors[0],src),2*norms[0])
        var = ball(F(dot(src,src),4*norms[0])-mean**2,MOMENT)
        demand(var.lo>0,"positive connected weight")
        strengths = []
        for j in (1,2):
            a = ball(F(dot(vectors[j],src)**2,4*norms[0]*norms[j]),MOMENT)
            demand(a.lo>0,"bright state")
            item = dict(weight=(a/n).pair(),fraction=(a/var).pair())
            if name=="X":
                response = h*(F(dot(vectors[j],op(vectors[j])),2*norms[j])-mean)/2
                item["B"] = ball(response,MOMENT).pair()
            strengths.append(item)
        output[name] = dict(static=(var/n).pair(),poles=strengths)
    return dict(n=n,delta=str(d),h=str(h),E3_invariant_lower=str(lb-6*HRAD),
                poles=[p.pair() for p in levels],dimer_proxy=bind.pair(),**output)


def run(path):
    info = source(CODE_LINE,[path])
    doc = verified(path)
    demand(doc["passed"] and F(doc["h_err"])==HRAD,"zero data")
    rows = []
    refs = []
    for n in SIZES:
        t,c = fourth(n)
        refs.append(dict(n=n,t=str(t),**c))
        for x in doc["rows"]:
            if x["n"]==n:
                result = lines(n,F(x["delta"]),F(x["h"]),t)
                rows.append(result)
    demand(len(rows)==18 and info==source(CODE_LINE,[path]),"coverage or drift")
    return dict(**info,passed=True,refs=refs,rows=rows,rho=str(RHO),moment_budget=str(MOMENT),
                scope="Two poles of the uniform, reflection-even channel only. No asymptotic binding claim.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zero",type=Path,default=RUN/"zero.json")
    parser.add_argument("--output",required=True,type=Path)
    args = parser.parse_args()
    write(args.output,run(args.zero))
