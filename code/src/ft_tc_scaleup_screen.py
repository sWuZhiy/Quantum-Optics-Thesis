"""Prioritize measurable peak locations separately from absolute jump size."""
import os
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"
import argparse
from pathlib import Path
import math
import numpy as np
from ft_tc_scaleup_rings import blocks,spectrum,thermo,SRC
from ft_tc_scaleup_mix import CODE,Table,Wider,station
from ft_tc_scaleup_dyn_extension import solve,SOURCES
from ft_tc_upper_join import verified
from ft_tc_scale_field import provenance
from ft_tc_open_trace import demand
from ft_tc_global_report import write


def compare(row):
    p,q=row["P_peak"],row["Q_peak"]
    demand(min(p["P"],q["Q"],p["Q"],q["P"])>0,"signed heat orientation")
    def contrast(x,y):
        return (x-y)/(x+y)
    c=[contrast(p["P"],row["P0"]),contrast(p["P"],q["P"]),contrast(q["Q"],p["Q"])]
    return dict(tP=p["T"],tQ=q["T"],contrast=c,limit=min(c),P=p["P"],Q=q["Q"],
                joint_T=row["joint"]["T"])


def sample(label,tag,s,L):
    p=blocks(L,float(label))
    t,h,g=s["T"],math.sqrt(s["x"]),s["g"]
    x=(1-np.cos(np.pi*np.arange(25)/24))*1.5*h*h
    delta=-.04*np.cos(np.pi*np.arange(11)/10)
    mat=[]
    for u in x:
        E,_=spectrum(L,p,math.sqrt(u))
        mat.append([thermo(L,E,t*(1+r))[:2] for r in delta])
    m=np.array(mat)
    vals=m-m[0]+x[:,None,None]/(16*g*g)
    return dict(L=L,n=24,x=x.tolist(),relative_dt=delta.tolist(),
                samples={tag:dict(T=t,h=h,g=g,thermal=vals.tolist())})


def run(folder):
    src=folder/"field"/"scan.json"
    z=verified(src)
    out={}
    for v in z["cases"]:
        label=v["label"]
        if not .30<=float(label)<=.3995:
            continue
        cut=v["raw"][-1]
        rows=[compare(r) for r in [*v["raw"][-2:],v["half_T"],v["half_x"],v["accelerated"][-1]]]
        demand(all(r["tQ"]>r["tP"] for r in rows),"empirical ordering")
        worst=min(r["limit"] for r in rows)
        best=max(r["limit"] for r in rows)
        out[label]=dict(main=compare(cut),range=[worst,best],L=cut["n"],rows=rows)
        if label in ("0.38","0.39","0.395"):
            tag="joint"
            s=cut[tag]
            anchor=(s["T"],math.sqrt(s["x"]),s["g"])
            dyn=solve(label,tag,anchor)
            tables=[sample(label,tag,s,L) for L in (11,12,13)]
            cost=station(tables,tag,dyn)
            out[label].update(thermal=tables,mode=dyn,cost=cost)
            print(label,round(cost["windows"]["one"]["threshold"]["N"]),flush=True)
    choices=[]
    for eps in (.0001,.001,.005,.01,.02,.05,.1):
        candidates=[(y["main"]["P"],d) for d,y in out.items() if y["range"][0]>eps]
        winner=max(candidates)[1]
        demand(out[winner]["main"]["Q"]==max(out[d]["main"]["Q"] for _,d in candidates),
               "different Pareto choices")
        choices.append(dict(eps=eps,label=winner))
    code=tuple(dict.fromkeys((*CODE,*SOURCES,*SRC,"scaleup_dyn_extension","scaleup_screen")))
    return dict(**provenance(code,[src]),cases=out,choices=choices,passed=True,
                scope="Discrete-grid comparisons based on finite spin rings, no instrument model.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
