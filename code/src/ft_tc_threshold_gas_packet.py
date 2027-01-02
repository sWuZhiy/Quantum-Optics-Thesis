"""Variational spin spectral weights and a possible second pole below the two-mode threshold."""
import argparse
from pathlib import Path
import os

if __name__=="__main__":
    for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.linalg import eigh, null_space
import ft_tc_descent_tangent as tm
from ft_tc_threshold_gas_spectrum import demand, write
from ft_tc_threshold_gas_poles import DELTAS, CODE_POLES, pair_summary


CODE_PACKET = CODE_POLES+("descent_tangent","threshold_gas_packet")
LIMITS = ((4,1),(6,1),(8,1),(10,1),(12,1),(14,1),(16,1),(8,2),(12,2),(8,3),(12,3))
MESHES = ((8,64,.0002),(12,64,.0002),(12,128,.0001))


def matrix(parts,k):
    K,T1,M,Ni,Ne = parts
    z = np.exp(1j*k) if k else 1.
    W = z*T1+z*z*Ne@np.linalg.solve(np.eye(len(M))-z*M,Ni)
    mat = K+W.T+W.conj()
    demand(np.max(np.abs(mat-mat.conj().T))<1e-10,"projected Hermiticity")
    return .5*(mat+mat.conj().T)


def probe(state,parts,n,op):
    """Tangent source for a uniform sum. Center first, then enforce the left gauge."""
    A,R,c = state
    A,R = tm.join(A,n),tm.join(R,n)
    D = len(c)
    V = null_space(A.reshape(-1,D).T).reshape(-1,D,(2**n-1)*D)
    o = op
    for i in range(1,n):
        o = np.kron(o,np.eye(2))+np.kron(np.eye(2**i),op)
    U = A*c
    b = np.einsum("st,tij->sij",o,U)
    b -= np.sum(U*b)*U
    rhs = sum(a.T@v for a,v in zip(A,b))
    M = parts[2]
    sol = np.linalg.solve(np.eye(len(M))-M,rhs.ravel()).reshape(D,D)
    b = b-A@sol+sol@R
    gauge = sum(a.T@v for a,v in zip(A,b))
    u = sum(x.T@y for x,y in zip(V,b)).ravel()
    demand(abs(u@u-np.sum(b*b))<1e-11 and np.linalg.norm(gauge)<1e-10,"probe gauge")
    return u


def bright(d,D,n):
    h,q,state,m = tm.coexist(d,D)
    parts = tm.tangent(state,m,d,h,n)
    H = matrix(parts,0.)
    e,v = eigh(H,subset_by_index=[0,5])
    residual = float(np.max(np.linalg.norm(H@v-v*e,axis=0)))
    demand(residual<1e-10 and abs(e[0]-tm.gap(parts)[0])<1.e-10,"zero pole")
    measures = {}
    for label,op in (("X",tm.X/2),("Z",np.diag(tm.Z)/2)):
        u = probe(state,parts,n,op)
        weight = (v.T@u)**2/n
        total = u@u/n
        first = u@H@u/n
        chi = 2*u@np.linalg.solve(H,u)/n
        demand(weight.sum()<=total+1e-12 and weight@e<=first+1e-12,"spectral sums")
        measures[label] = dict(static=total,first_moment=first,weight=weight.tolist(),
                               fraction=(weight/total).tolist(),susceptibility=chi,
                               susceptibility_fraction=(2*weight/e/chi).tolist())
    # With a folded unit cell the sorted spectrum contains nonzero physical momenta.
    # Track the two lowest levels with appreciable UNIFORM spectral weight in both probes.
    picks = [i for i in range(len(e)) if min(measures[k]["fraction"][i] for k in ("Z","X"))>1e-4][:2]
    err = abs(measures["Z"]["first_moment"]-h*q["sx"]/4)
    demand(len(picks)==2 and picks[0]==0 and err<1.e-5,"bright poles or f-sum")
    return dict(delta=d,D=D,block=n,h=h,ground_residual=q["res"],eigen_residual=residual,
                ground_energy=q["e"],energies=e.tolist(),bright=picks,
                dimer_proxy=2*e[0]-e[picks[1]],Z_sum_rule_error=err,**measures)


def spectrum(parts,N):
    rows = []
    res = []
    for k in np.linspace(0,np.pi,N+1):
        H = matrix(parts,k)
        e,v = eigh(H,subset_by_index=[0,2])
        rows.append(e)
        res.append(float(np.max(np.linalg.norm(H@v-v*e,axis=0))))
    demand(max(res)<1e-10,"band residual")
    return np.array(rows),max(res)


def response(t,kappa,d,energy,field):
    """Two isolated-mode terms. Each logarithm uses its own gap; no finite-T proof here."""
    L = 1-kappa
    N = len(energy)-1
    weights = np.ones(N+1)/N
    weights[0] *= .5
    weights[-1] *= .5
    modes = []
    for energy_i,b in zip(energy.T[:2],field.T[:2]):
        gap = energy_i[0]
        occ = weights*np.exp(-(energy_i-gap)/t)
        gain = occ@(b-L*t)
        loggain = np.log10(abs(gain)/kappa)-gap/(t*np.log(10.))
        modes.append(dict(scaled=gain,log10_abs=loggain,sign=int(np.sign(gain))))
    # Infinite classical normal branch by a rationalized transfer eigenvalue.
    s = 1-np.exp(-d/t)
    power = np.exp(-(.8+d)/t)
    factor = 2/(s+np.sqrt(s*s+4*power))
    corr = np.log1p(factor*power)/power if power>1.e-250 else factor
    lognormal = np.log10(L*t*corr/kappa)-(.8+d)/(t*np.log(10.))
    return dict(T=t,first=modes[0],second=modes[1],log10_normal=lognormal,
                log10_second_over_first=modes[1]["log10_abs"]-modes[0]["log10_abs"])


def scan(d,D,N,dx):
    h,q,state,m = tm.coexist(d,D)
    x = h*h
    grid = []
    residual = []
    phi = []
    for j in (0,1,-1):
        y = np.sqrt(x+j*dx)
        z,s,e = (q,state,m) if j==0 else tm.ground(d,y,D,state)
        band,r = spectrum(tm.tangent(s,e,d,y),N)
        grid.append(band)
        residual.append(max(r,z["res"]))
        phi.append(z["f"])
    energy,plus,minus = grid
    field = -x*(plus-minus)/(2*dx)
    kappa = -x*(phi[1]-phi[2])/(2*dx*q["p"])
    demand(0<kappa<1 and np.all(np.diff(energy[:,:2],axis=0)>0),"sampled band minima")
    readings = [response(t,kappa,d,energy,field) for t in (.0004,.01,.02,.03,.04,.05,.075,.1)]
    return dict(delta=d,D=D,h=h,N=N,dx=dx,kappa=kappa,max_residual=max(residual),
                energies=energy.tolist(),B=field.tolist(),temperatures=readings,
                **pair_summary(energy))


def run():
    info = tm.data_source(CODE_PACKET)
    zero = []
    for d in DELTAS:
        for D,n in LIMITS:
            a = bright(d,D,n)
            zero.append(a)
            print(d,D,n,"2Gamma-bright2",a["dimer_proxy"],flush=True)
    bands = []
    for d in DELTAS:
        for D,N,dx in MESHES:
            a = scan(d,D,N,dx)
            print(d,D,N,dx,a["min_pair_minus_second"],a["B"][0],flush=True)
            bands.append(a)
    demand(info==tm.data_source(CODE_PACKET),"source drift")
    return dict(**info,passed=True,zero=zero,bands=bands,
                scope="Projected tangent-space poles. A positive pair margin is a numerical diagnostic only.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    write(parser.parse_args().output,run())
