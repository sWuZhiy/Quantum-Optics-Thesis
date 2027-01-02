"""Momentum-resolved finite-ring poles and uniform spin spectral weights."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from ft_tc_descent_gap import Periodic, Doublet, point
from ft_tc_threshold_gas_spectrum import CODE, source, demand, write


CODE_POLES = CODE+("scaleup_field_gap","descent_gap","threshold_gas_poles")
DELTAS = (.14769,.148,.175)
SIZES = (8,10,12,14,16,18)


def continuum(energy):
    """Discrete minimum of two first energies at fixed total momentum on an even grid."""
    extended = np.r_[energy,energy[-2:0:-1]]
    return np.array([np.min(extended+np.roll(extended,j)) for j in range(len(energy))])


def pair_summary(energy):
    pair = continuum(energy[:,0])
    return dict(free_pair=pair.tolist(),binding_proxy=(pair-energy[:,1]).tolist(),
                min_pair_minus_first=float(np.min(pair-energy[:,0])),
                min_pair_minus_second=float(np.min(pair-energy[:,1])),
                min_third_minus_second=float(np.min(energy[:,2]-energy[:,1])))


def zero_weights(n,x,z,v,ham,e0,h,energy,shape):
    """Uniform X and Z carry Pauli/2 normalization. Z has its elastic part removed."""
    row = {}
    sx = 2*v[:,0]@(x@v[:,0])/n
    for label,val in (("X",x@v[:,0]),("Z",z*v[:,0])):
        u = val-v[:,0]*(v[:,0]@val)
        total = u@u/n
        first = (u@(ham@u)-e0*(u@u))/n
        amp = ((v[:,1:].T@u)**2)/n
        frac = amp/total
        demand(frac.sum()<1+1e-12 and amp@energy<=first+1e-12,"spectral sum")
        row[label] = dict(static=total,first_moment=first,weight=amp.tolist(),
                          fraction=frac.tolist(),first_fraction=(amp*energy/first).tolist())
    row["Z_sum_rule_error"] = abs(row["Z"]["first_moment"]-h*sx/4)
    susceptibility = 2*shape["P"]*(1-2*shape["kappa"])/h**2
    row["X"]["susceptibility"] = susceptibility
    row["X"]["susceptibility_fraction"] = (2*np.asarray(row["X"]["weight"])/energy/susceptibility).tolist()
    demand(row["Z_sum_rule_error"]<1e-10 and sum(row["X"]["susceptibility_fraction"])<1.00001,
           "Z f-sum or X susceptibility")
    return row


def rings(n,d):
    data = point(Doublet(n),d)
    h = data["h"]
    lattice = Periodic(n)
    vec = []
    res = []
    dimensions = []
    # The largest ring is used only for the k=0 spectroscopy.
    for j in range(n//2+1 if n<=16 else 1):
        b,z,x = lattice.block(j)
        if j==0:
            x = x.real
        dimensions.append(len(z))
        ham = diags(b+d*z,format="csr")-h*x
        seed = np.exp(-.3*z)*(1+.4*np.cos(np.arange(len(z))))
        e,v = eigsh(ham,k=5 if j==0 else 4,which="SA",tol=2e-13,v0=seed)
        sort = np.argsort(e)
        e,v = e[sort],v[:,sort]
        err = np.linalg.norm(ham@v-v*e,axis=0)
        res.append(float(np.max(err)))
        mu = np.real(np.sum(v.conj()*(x@v),axis=0))
        if j==0:
            e0,mu0 = e[0],mu[0]
            strengths = zero_weights(n,x,z,v,ham,e0,h,e[1:]-e0,data)
            mu,e = mu[1:],e[1:]
        vec.append([e-e0,h*(mu-mu0)/2])
    energy,field = np.array(vec).transpose(1,0,2)
    demand(max(res)<1.e-10 and abs(energy[0,0]-data["gap"])<1.e-10 and
           abs(field[0,0]+h*h*data["gap_x"])<1.e-10 and
           abs(e0+n*data["P"])<1.e-10,"independent k=0 reference")
    extra = {}
    if n<=16:
        demand(dimensions[0]+dimensions[-1]+2*sum(dimensions[1:-1])==1<<n,"momentum partition")
        demand(np.all(np.diff(energy[:,0])>0),"band bottom")
        extra = pair_summary(energy)
    return dict(n=n,delta=d,h=h,P=data["P"],kappa=data["kappa"],
                dimension=dimensions,max_residual=max(res),energies=energy.tolist(),
                B=field.tolist(),zero_momentum=strengths,dimer_proxy=2*energy[0,0]-energy[0,1],
                **extra)


def run():
    info = source(CODE_POLES)
    rows = []
    for d in DELTAS:
        for n in SIZES:
            x = rings(n,d)
            rows.append(x)
            print(d,n,"2Gamma-E_two",x["dimer_proxy"],
                  "min margin",x.get("min_pair_minus_second"),flush=True)
    demand(info==source(CODE_POLES),"source drift")
    return dict(**info,passed=True,rows=rows,
                scope="Low states of spin rings at a stationary h. Pair threshold from discrete first levels, not scattering data.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    write(parser.parse_args().output,run())
