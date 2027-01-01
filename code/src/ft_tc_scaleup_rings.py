"""Independent finite-field spin spectra for the finite-N crossover calculation.

The spin ring size L used to approximate an intensive pressure is distinct
from N, the physical size that multiplies the action. No field derivatives
from the analytic chain chart enter these samples.
"""
from pathlib import Path
import argparse
import os

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"
import numpy as np
from scipy.linalg import eigvalsh, solve
from ft_tc_translation_ed import translation_data, allowed_orbits, sector_matrix
from ft_tc_scale_field import provenance
from ft_tc_global_report import ROOT, write
from ft_tc_open_trace import demand
from ft_tc_upper_join import verified

OLD=ROOT/"results/runs/2027-01-01-ft-tc-strong"
SRC=("scaleup_rings","translation_ed","scale_field","upper_join","open_trace","global_report")
CUT={"0.3985":.012,"0.3995":.0055}


def midpoint(y):
    return (float(y[0])+float(y[1]))/2


def settings():
    answer={}
    for k in (9,10):
        for c in verified(OLD/f"peaks{k}.json")["cases"]:
            answer[c["delta"]]={name:{m:midpoint(s[m]) for m in ("T","g","P","Q","x")}
                                for name,s in c["stations"].items()}
    for entry in verified(OLD/"size_mean.json")["cases"]:
        for name,z in entry["stations"].items():
            b=z["exact"]["best"]
            answer[entry["delta"]][name].update(tau=float(b["tau"]),old=b["N"])
    return answer


def blocks(L,delta):
    # Vacuum with all bits set is the zero of energy.
    reps=translation_data(L)["representatives"]
    energies=np.array([.4*(int(s)^((int(s)<<1) % (1<<L) | (int(s)>>(L-1)))).bit_count()
                       +delta*(L-int(s).bit_count()) for s in reps])
    answer=[]
    for k in range(L//2+1):
        diag=energies[allowed_orbits(L,k)]
        x=sector_matrix(0,0,1,L,k)
        demand(np.max(np.abs(x-x.T.conj()))<1e-11,"nonhermitian block")
        answer.append((x,diag,1 if k==0 or 2*k==L else 2))
    return answer


def spectrum(L,parts,h):
    values=[]
    ground_shift=0.
    for k,(x,diag,mult) in enumerate(parts):
        a=h*x
        a.flat[::len(diag)+1]=diag
        w=eigvalsh(a,driver="evd",check_finite=False)
        if k==0:
            # A Schur complement through the vacuum avoids losing digits in
            # the thermal log at exponentially close coexistence pressures.
            j=diag.argmin()
            mask=np.arange(len(diag))!=j
            b=a[mask,j]
            m=a[np.ix_(mask,mask)]
            e=w[0]
            for _ in range(3):
                z=solve(m-e*np.eye(len(m)),b,assume_a="pos",check_finite=False)
                e-=(e+b@z)/(1+z@z)
            ground_shift=abs(e-w[0])
            demand(ground_shift<1e-11 and w[1]>e,"vacuum root")
            w[0]=e
        values.extend([w]*mult)
    energy=np.concatenate(values)
    demand(len(energy)==1<<L and energy.argmin()==0,"complete ring")
    return energy,float(ground_shift)


def thermo(L,E,t):
    # Free energy, energy, and its first two T derivatives.
    y=E-E[0]
    b=np.exp(-y/t)
    a=b[1:].sum()
    z=1+a
    u=(b@y)/z
    dy=y-u
    c=(b@(dy*dy))/z/t**2
    cp=(b@(dy*dy*dy))/z/t**4-2*c/t
    return np.array([E[0]-t*np.log1p(a),E[0]+u,c,cp])/L


def sample(label,L,n,s):
    parts=blocks(L,float(label))
    xs=(1-np.cos(np.pi*np.arange(n+1)/n))*CUT[label]/2
    data={name:[] for name in s}
    shifts=[]
    for x in xs:
        E,r=spectrum(L,parts,np.sqrt(x))
        shifts.append(r)
        for name,info in s.items():
            data[name].append(thermo(L,E,info["T"]))
    out={}
    for key,v in data.items():
        mat=np.asarray(v)
        z=mat-mat[0]
        z[:,:2]+=xs[:,None]/(16*s[key]["g"]**2)
        out[key]={"spin0":mat[0].tolist(),"thermal":z.tolist()}
    return dict(L=L,n=n,x=xs.tolist(),max_ground_shift=max(shifts),samples=out)


def run(lengths=(7,8,9,10,11,12,13),n=16):
    demand(8<=n<=64 and min(lengths)>=4,"size or nodes")
    conf=settings()
    paths=[OLD/v for v in ("peaks9.json","peaks10.json","size_mean.json")]
    meta=provenance(SRC,paths)
    data={}
    for label,s in conf.items():
        data[label]=[]
        for L in lengths:
            row=sample(label,L,n,s)
            data[label].append(row)
            print(label,L,row["max_ground_shift"],flush=True)
    demand(meta["hashes"]==provenance(SRC,paths)["hashes"],"drift")
    return dict(**meta,settings=conf,cases=data,passed=True,
                columns=["D","U_minus_zero","Cv_minus_zero","dCv_minus_zero"],
                scope="Small periodic spin rings only. No photon Hilbert space in these spectra.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lengths",type=int,nargs="+",default=[7,8,9,10,11,12,13])
    p.add_argument("--nodes",type=int,default=16)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    write(args.output,run(args.lengths,args.nodes))
