"""Separate one-particle, higher-state and displacement effects using full ring spectra."""
import argparse
import os
if __name__ == "__main__":
    for key in ("MKL_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"
import json
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import brentq
from ft_tc_descent_gap_band import (CODE, Dilute, SOURCE, ROOT, require, provenance, write)
from ft_tc_scaleup_field_activation import excitations, thermal_projection
from ft_tc_scaleup_field_rings import levels

RING=ROOT/'results/runs/2027-01-02-ft-tc-return/mechanism/ring.json'
MODULES=(*CODE,"scaleup_field_rings","scaleup_field_activation","descent_gap_heat")


class Variation:
    def __init__(self,p,n):
        h,d=p['h'],p['delta']
        self.p,self.n=p,n
        e,u,w=excitations(n,h,d)
        self.ordered=(e,u,w)
        g,a=levels(n,d,0)
        mask=g>g.min()+1e-8
        self.normal=g[mask]-g.min(),0*g[mask],a[mask]
        self.model=Dilute(p,2,n)
        for e_i,u_i,m in zip(self.model.e,self.model.u,self.model.w,strict=True):
            hits=np.abs(e-e_i)<1e-8
            require(w[hits].sum()==round(m*n) and np.max(abs(u[hits]-u_i))<1e-9,
                    "momentum sectors versus full spectra")
        require(abs(self.normal[0].min()-self.model.g0)<1e-10,"zero gap")

    def data(self,t):
        p=self.p
        E=p["gap"]
        y=thermal_projection(t,E,self.ordered)/self.n
        z=thermal_projection(t,E,self.normal)/self.n
        v=self.model
        w=v.w*np.exp(-v.d/t)
        offset=v.b-v.L*t
        fl=np.array([w@offset,w@(v.e*offset-v.L*t*t)])
        zero=v.L*t*np.exp(-(v.g0-E)/t)*np.array([1.,v.g0+t])
        c=p['x']*y[1]-v.L*y[0]
        dc=E*c+t*t*(p['x']*y[3]-v.L*y[2])
        cr=v.L*z[0]
        dcr=E*cr+t*t*v.L*z[2]
        full=np.array([c,dc])
        reference=np.array([cr,dcr])
        return np.array([fl, fl+zero, fl+reference, full+zero, full+reference])

    def locate(self):
        p=self.p
        lo,hi=-p['x']*p['gap_x']/self.model.L/4,.17
        store={}
        for j,key in enumerate(("ordered_single","both_single","normal_full","ordered_full","both_full")):
            y=lambda t:self.data(t)[j]
            f=lambda t:y(t)[1]
            require(f(lo)>0,"peak start")
            for stop in np.linspace(lo,hi,80)[1:]:
                if f(stop)<0:
                    break
            else:
                store[key]=None
                continue
            t=brentq(f,lo,stop,xtol=1e-17,rtol=5e-15)
            v=y(t)[0]
            require(v>0 and y(.999*t)[1]>0>y(1.001*t)[1],"positive local peak")
            log=np.log10(v/p['kappa'])-p["gap"]/(t*np.log(10.))
            store[key]=dict(T=t,log10_K=log)
        return store

def run():
    files=[SOURCE,RING]
    info=provenance(MODULES,files)
    src=json.loads(SOURCE.read_bytes())
    ref=json.loads(RING.read_bytes())
    require(src["passed"] and ref["passed"],"inputs")
    rows=[]
    for r in src["rings"][:3]:
        n=r["n"]
        for p in r["fields"][2:]:
            d=p["delta"]
            a=Variation(p,n)
            data=a.locate()
            require(data["both_full"] is not None,"unresolved full pressure")
            fine=a.model.peak()
            term=data["both_single"]
            require(abs(fine["T"]-term["T"])<1e-10 and
                    abs(fine["log10_K"]-term["log10_K"])<1e-7,"single level quadrature")
            vals=[row for row in ref["rows"] if row["d"]==d and row["n"]==n]
            record=dict(n=n,d=d,peak=data)
            if vals:
                chosen=max(vals,key=lambda y:y["m"])
                z=chosen['P']
                record["coexistence"]=dict(T=z["T"],K=z["H"],TQ=chosen["Q"]["T"],HQ=chosen["Q"]["H"])
                record["components_at_TP"]=a.data(z["T"]).tolist()
            rows.append(record)
            print(n,d,data["both_full"],flush=True)
    require(info==provenance(MODULES,files),"source drift")
    return dict(**info,passed=True,rows=rows,threads=1,numpy=np.__version__,scipy=scipy.__version__,
                scope="First variation using complete finite-ring excited states. Local roots only.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
