"""Spin momentum sectors at fixed Delta, for a finite-size readout study.

This worker is independent of the analytic free-energy coefficients.  Store
all spin eigenvalues and a table of nonzero-frequency Kubo responses, with
an exact double-precision longitudinal input shared by every sector.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
from datetime import datetime,timezone

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from scipy.linalg import eigh,eigvalsh

from ft_tc_deep_light12 import standing_sectors
from ft_tc_low_photon import require,marginal


BASE="a45f41dfe9b1105a43522dcf8dd4f56da04bcb69"
NAMES=("crossing_spectrum","deep_light12","deep_light","low_photon")
DELTA=0.0448192072001923
G=0.42754885785576754
TC=0.21389876500069873
THERMAL=0.18356067610438283
ORDER=16
PANELS=12
MODES=16
BETA0,BETA1=4.0,12.0
NB=16


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def sources(names):
    return {"code/src/ft_tc_"+n+".py":sha(Path(__file__).with_name("ft_tc_"+n+".py"))
            for n in names}


def metadata(names):
    return dict(base=BASE,python=platform.python_version(),numpy=np.__version__,
                scipy=scipy.__version__,start=now(),hashes=sources(names),seed=None,
                delta=DELTA,g=G,Tstar=TC,cold_scale=THERMAL,J="-0.2",omega="1")


def lobatto(n):
    return .5*(1-np.cos(np.pi*np.arange(n+1)/n))


def fields():
    return np.r_[np.concatenate([.125*(j+lobatto(ORDER)[:-1]) for j in range(PANELS)]),
                 .125*PANELS]


def betas():
    return BETA0+(BETA1-BETA0)*lobatto(NB)


def stamp(root,meta,**data):
    file=root/"table.npz"
    if file.exists(): raise FileExistsError(file)
    np.savez_compressed(file,**data)
    out=dict(**meta,end=now(),passed=True,payload=sha(file))
    with (root/"record.json").open("x",encoding="ascii",newline="\n") as f:
        json.dump(out,f,indent=2,allow_nan=False)
        f.write("\n")


def load(root,names=NAMES):
    meta=json.loads((root/"record.json").read_bytes())
    file=root/"table.npz"
    require(meta["passed"] and meta["base"]==BASE and meta["hashes"]==sources(names)
            and (meta["delta"],meta["g"],meta["Tstar"])==(DELTA,G,TC)
            and sha(file)==meta["payload"],"archive provenance")
    with np.load(file,allow_pickle=False) as packet:
        return meta,{key:packet[key] for key in packet}


def matrices(n,d=DELTA):
    out=[]
    for mult,pieces,x in standing_sectors(n):
        diag=np.concatenate([-.2*b.diagonal()+d*s.diagonal()/2 for b,s in pieces])
        off=np.zeros((len(diag),len(diag)))
        l=x.shape[0]
        off[:l,l:]=.5*x
        off[l:,:l]=.5*x.T
        out.append((mult,diag,off))
    require(sum(m*len(z) for m,z,_ in out)==2**n,"spin dimension")
    return out


def blocks(spin,h,energy_only=False):
    result=[]
    for mult,d,op in spin:
        matrix=h*op+np.diag(d)
        if energy_only:
            e=eigvalsh(matrix,driver="evr",check_finite=False)
            v=None
        else:
            e,q=eigh(matrix,driver="evd",check_finite=False)
            v=q.T@(op@q)
        result.append((mult,e,v))
    return result


def chi(states,n,beta,modes=MODES):
    """Connected susceptibility at nonzero Matsubara frequencies.

    Add the leading three large-frequency numerator moments as diagnostics.
    """
    e0=min(e[0] for _,e,_ in states)
    pairs=[]
    z=np.zeros(len(beta))
    for mult,e,v in states:
        i,j=np.triu_indices(len(e),1)
        p=np.exp(-np.outer(beta,e-e0))
        z+=mult*p.sum(axis=1)
        gap=e[j]-e[i]
        pairs.append((gap**2,(p[:,i]-p[:,j])*(2*mult/n*gap*v[i,j]**2)))
    e2=np.concatenate([a for a,b in pairs])
    w=np.concatenate([b for a,b in pairs],axis=1)/z[:,None]
    require(np.min(w)>=-2.e-14,"Lehmann measure")
    result=np.empty((len(beta),modes+3))
    for k,b in enumerate(beta):
        freq=(2*np.pi/b*np.arange(1,modes+1))**2
        result[k,:modes]=(1/(freq[:,None]+e2))@w[k]
    for j in range(3): result[:,modes+j]=w@(e2**j)
    return result


def build(n,root):
    meta=metadata(NAMES)
    root.mkdir(exist_ok=False,parents=True)
    h=fields()
    b=betas()
    spin=matrices(n)
    spectrum=[]
    response=[]
    for j,x in enumerate(h):
        data=blocks(spin,x,n>10)
        level=np.sort(np.concatenate([u for m,u,_ in data for _ in range(m)]))
        # Trace and second moment in an independent Pauli basis.
        err=abs(np.mean(level**2)-n*(.2**2+(DELTA**2+x**2)/4))
        require(err<1e-11 and abs(level.mean())<1e-12,"spectral moments")
        spectrum.append(level)
        if n<=10:
            response.append(chi(data,n,b))
        (root/"status.txt").write_text(f"{j+1}/{len(h)}",encoding="ascii")
    stamp(root,dict(**meta,n=n,order=ORDER,panels=PANELS,modes=MODES),
          h=h,beta=b,energies=np.asarray(spectrum),response=np.asarray(response))


def readout(rho):
    """Full oscillator position moments on a state of bounded number support."""
    n=len(rho)
    a=np.diag(np.sqrt(np.arange(1,n+4)),1)
    x=a+a.T
    xx=x@x
    m2=np.sum(rho*xx[:n,:n])
    m4=np.sum(rho*(xx@xx)[:n,:n])
    return np.array([m2,m4,1-m4/(3*m2*m2),rho[-1,-1]])


def check_small(n,root):
    meta=metadata(NAMES)
    root.mkdir(exist_ok=False,parents=True)
    temps=np.array([.12,.16,TC,.25])
    cuts=(12,18,24)
    results=[]
    for k,cut in enumerate(cuts):
        row=[]
        for T in temps:
            rho,_,_=marginal(n,DELTA,G,T,cut)
            row.append(readout(rho))
        results.append(row)
        (root/"status.txt").write_text(f"{k+1}/{len(cuts)}",encoding="ascii")
    vals=np.asarray(results)
    require(abs(vals[-1,:,:3]-vals[-2,:,:3]).max()<1e-4,"photon cutoff")
    stamp(root,dict(**meta,n=n),T=temps,levels=np.asarray(cuts),moments=vals)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--id",type=int,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    jobs=(("spin",10),("spin",11),("spin",12),("spin",9),("spin",8),("ed",8))
    require(0<=args.id<len(jobs),"job")
    todo=[jobs[args.id]]
    if args.id==4: todo.extend(("spin",n) for n in (7,6,5,4,3))
    if args.id==5: todo.extend(("ed",n) for n in (6,4))
    for kind,n in todo:
        (build if kind=="spin" else check_small)(n,args.output/(kind+str(n)))
