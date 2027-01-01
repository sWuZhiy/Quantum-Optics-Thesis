"""Direct finite-field data at six fixed temperatures below Delta=0.3985."""
from pathlib import Path
import argparse
import os

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
from ft_tc_scaleup_rings import blocks,spectrum,thermo,SRC
from ft_tc_scale_field import provenance
from ft_tc_global_report import write
from ft_tc_open_trace import demand

# Pilot choices from 12-spin scans. Temperatures stay fixed when L changes.
REF={
    "0.3":dict(P=(.0930748985,.4747414288,.5234915904),
               joint=(.1744405458,.4343412257,.5225161165),
               Q=(.1977334706,.384755056,.5217341814)),
    "0.35":dict(P=(.1100625246,.3479315512,.535962506),
                joint=(.1712288964,.3186767899,.5353868936),
                Q=(.1904082959,.280241266,.534928469))}
MODULES=("scaleup_wide",*SRC)


def sample(label,L,n,nt):
    parts=blocks(L,float(label))
    xs=(1-np.cos(np.pi*np.arange(n+1)/n))*(.35 if label=="0.3" else .1875)
    dt=-.04*np.cos(np.pi*np.arange(nt+1)/nt)
    data={name:[] for name in REF[label]}
    shifts=[]
    for x in xs:
        E,r=spectrum(L,parts,np.sqrt(x))
        shifts.append(r)
        for name,(t,h,g) in REF[label].items():
            data[name].append([thermo(L,E,t*(1+v))[:2] for v in dt])
    out={}
    for key,v in data.items():
        t,h,g=REF[label][key]
        mat=np.asarray(v)
        z=mat-mat[0]
        z+=xs[:,None,None]/(16*g*g)
        out[key]=dict(T=t,h=h,g=g,thermal=z.tolist())
    return dict(L=L,n=n,x=xs.tolist(),relative_dt=dt.tolist(),max_ground_shift=max(shifts),
                samples=out)


def run(lengths=(8,9,10,11,12,13),n=24,nt=10):
    demand(12<=n<=64 and 6<=nt<=24 and nt%2==0 and min(lengths)>=4,"size or nodes")
    meta=provenance(MODULES)
    data={}
    for label in REF:
        data[label]=[]
        for L in lengths:
            row=sample(label,L,n,nt)
            data[label].append(row)
            print(label,L,row["max_ground_shift"],flush=True)
    demand(meta["hashes"]==provenance(MODULES)["hashes"],"drift")
    return dict(**meta,cases=data,passed=True,columns=["D","U_minus_zero"],
                scope="Pilot T is fixed. Re-estimate coexistence separately at each spin ring L.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lengths",type=int,nargs="+",default=[8,9,10,11,12,13])
    p.add_argument("--nodes",type=int,default=24)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    write(args.output,run(args.lengths,args.nodes))
