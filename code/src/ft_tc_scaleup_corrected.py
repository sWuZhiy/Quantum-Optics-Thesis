"""Sensitivity of the crossover to the next non-Gaussian term and calibration."""
import argparse
from pathlib import Path
import numpy as np
from numpy.polynomial.polynomial import polyval

from ft_tc_scaleup_mix import CODE, Mixture, Wider, Table, curve
from ft_tc_open_trace import demand
from ft_tc_global_report import write
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified


class Corrected:
    """Transport the 1/N term; no use of it as an error bound."""
    def attach(self,row):
        demand(abs(row["T"]-self.t)<1e-9,"station")
        u=self.x/row["x_ref"]
        demand(min(u)>=0 and max(u)<3.,"tabulated field range")
        self.next_g=row["g"]
        self.terms=[[polyval(u,row[key][k]) for k in ("logZ","E","n")]
                    for key in ("fit","fit_beta","fit_g")]

    def prepare(self,dt,dg=0.):
        base=super().prepare(dt,dg)
        db=-dt/(self.t*(self.t+dt))
        offset=self.s["g"]+dg-self.next_g
        terms=tuple(a+db*b+offset*c for a,b,c in zip(*self.terms,strict=True))
        return base,terms

    def average(self,prepared,N):
        (c,l,p,e,n,b),(a,u,m)=prepared
        return super().average((c,l+a/N,p,e,n+m/N,b+u/N),N)


class Narrow(Corrected,Mixture):
    pass


class Broad(Corrected,Wider):
    pass


def run(root):
    paths=[root/p for p in ("thermal/rings.json","thermal/wide.json","dyn/dynamic.json",
                            "dyn/extension.json","dyn/next.json","thermal/mixture.json")]
    r,w,d,e,a,base=map(verified,paths)
    cases={}
    for data,dyn in ((r,d),(w,e)):
        for label,rows in data["cases"].items():
            cases[label]={}
            for tag in ("P","joint","Q"):
                z=dyn["cases"][label][tag]
                old=base["cases"][label][tag]
                if "settings" in data:
                    m=Narrow(data["settings"][label][tag],curve(rows[-1],tag)[0],z)
                else:
                    m=Broad(Table(rows[-1],tag),z)
                m.attach(a["cases"][label][tag])
                out={}
                for name,station in old["windows"].items():
                    tau=station["tau"]
                    n=m.threshold(tau)["N"]
                    out[name]=dict(N=n,change=n/station["threshold"]["N"]-1)
                if tag=="joint" and label=="0.3985":
                    tau=m.s["tau"]*2.5
                    out["expanded"]=dict(N=m.threshold(tau)["N"],tau=tau,
                                         inf=m.infinite(tau).tolist())
                if tag=="joint" and label=="0.3":
                    for u in (3,4,5,6,7,10):
                        tau=.0001*u
                        out["window"+str(u)]=dict(N=m.threshold(tau)["N"],tau=tau,
                                                   inf=m.infinite(tau).tolist())
                cases[label][tag]=out
    maximum=max(abs(rec["change"]) for line in cases.values() for group in line.values()
                for rec in group.values() if "change" in rec)
    demand(maximum<.001,"check non-Gaussian change")
    return dict(**provenance((*CODE,"scaleup_corrected"),paths),passed=True,cases=cases,
                max_change=maximum,scope="Next-term sensitivity. No bound on higher corrections.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
