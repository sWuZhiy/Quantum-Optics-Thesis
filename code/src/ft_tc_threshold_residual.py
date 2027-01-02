"""Quantitative omitted thermal weights after removing one pole per momentum."""
import argparse
from pathlib import Path
import numpy as np
from ft_tc_return_mechanism_ring import MODULES, response, sectors
from ft_tc_threshold_corridor import (CODE as CC, fit, read_band, BPATH,
                                      provenance, demand, write)

CODE=tuple(dict.fromkeys((*CC,*MODULES,"threshold_residual")))
TS=(.04,.06,2/29,2/27,10/113,.09)
DS=(.14,.1425,.145,.146,.1476,.147693,.14770,.149,.151)


def split_poles(n,a):
    """Select by energy in each momentum subspace, including both endpoint parities."""
    e,w,u=a
    groups=[min(j,n-j) for j in range(n//2+1)]
    labels=[k for k in groups for _ in range(2 if 2*k in (0,n) else 1)]
    sizes=[len(z) for m,b,z,j in sectors(n)]
    demand(len(sizes)==len(labels),"endpoint blocks")
    k=np.repeat(labels,sizes)
    sel=np.zeros(len(e),bool)
    for j in groups:
        idx=np.where((k==j)&(e>1e-10))[0]
        sel[idx[np.argmin(e[idx])]]=True
    rest=(~sel)&(e>1.e-10)
    demand(w[sel].sum()==n and np.sum(w[rest])==2**n-1-n,"full spectrum")
    return sel,rest,k


def remainder(n,d,x):
    a=response(n,d,x)[-1]
    first,other,k=split_poles(n,a)
    e,w,u=a
    b=x*u*n
    g=np.min(e[first])
    g2=np.min(e[other])
    demand(min(g,g2-g)>1.5*max(TS) and k[np.argmin(np.where(first,e,np.inf))]==0,
           "temperature monotonicity")
    budgets=[]
    for t in TS:
        y=w*np.exp(-e/t)
        u,v=y[first].sum(),y[other].sum()
        z=u+v
        # Triangle inequality for normalized trace and 0 <= z-log(1+z) <= z^2/2.
        c=y[first]@abs(b[first])
        r=y[other]@abs(b[other])
        f=np.exp(g/t)/(np.sqrt(t)*n)
        budgets.append(dict(t=t,boltzmann=z,pressure=(v+.5*z*z)*f,
                            derivative=(r+z*c)*f/t,other=r*f/t,normalization=z*c*f/t))
    return dict(d=d,x=x,n=n,gap=g,second=g2,band=e[first].tolist(),
                k=k[first].tolist(),b=b[first].tolist(),budgets=budgets)


def run():
    info=provenance(CODE,[BPATH])
    base=read_band()[0]
    p=fit(base["steps"][-1]["raw"],"x",base["bounds"])
    results=[]
    for n in (8,10,12,14):
        ds=DS if n<14 else (.14,.147693,.151)
        m=15 if n<14 else 4
        rows=[remainder(n,d,x) for d in ds
                for x in np.linspace(np.sqrt(p(d)),np.sqrt(1.6),m+1)**2]
        worst=[]
        for i,t in enumerate(TS):
            a=max(rows,key=lambda r:r["budgets"][i]["derivative"])
            price=max(r["budgets"][i]["pressure"] for r in rows)
            worst.append(dict(t=t,d=a["d"],x=a["x"],pressure=price,
                              derivative=a["budgets"][i]["derivative"]))
        results.append(dict(rows=rows,n=n,worst=worst))
        print(n,worst[-2:],flush=True)
    demand(info==provenance(CODE,[BPATH]),"input drift")
    return dict(**info,passed=True,records=results,
                scope="Finite rings at fixed ordered fields. Bounds conditional on numerical "
                "eigenpairs. These retained states do not come with a uniform volume theorem.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
