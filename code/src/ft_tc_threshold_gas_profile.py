"""Cross-check a second spectral line using two-spin form factors at fixed separation."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.linalg import eigh, null_space
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from scipy.optimize import brentq
from ft_tc_descent_gap import Periodic
from ft_tc_threshold_gas_packet import CODE_PACKET, matrix, probe, tm
from ft_tc_threshold_gas_spectrum import RUN, demand, write
from ft_tc_upper_join import verified


CODE_PROFILE = CODE_PACKET+("upper_join","threshold_gas_profile")
FIELDS = (.148,.175)
DIMS = (8,12,16,20)


def continuation(parts,e):
    """Projected complex-momentum test: W(k) and W(-k) continue separately."""
    K,T1,M,Ni,Ne = parts
    def w(z):
        return z*T1+z*z*Ne@np.linalg.solve(np.eye(len(M))-z*M,Ni)
    radius = np.max(np.abs(np.linalg.eigvals(M)))
    cap = .42
    demand(radius*np.exp(cap)<1,"transfer pole")
    record = []

    def branch(alpha):
        spectrum = np.linalg.eigvals(K+w(np.exp(-alpha)).T+w(np.exp(alpha)))
        i,j = np.argsort(spectrum.real)[:2]
        separation = spectrum[j].real-spectrum[i].real
        value = spectrum[i]
        demand(separation>.1 and abs(value.imag)<1.e-10,"lowest continued energy")
        record.append((alpha,value.real,separation))
        return 2*value.real-e[1]
    a = brentq(branch,0,cap,xtol=1e-13)
    demand(abs(branch(a))<1.e-10 and abs(branch(0)-(2*e[0]-e[1]))<1.e-10,"root check")
    return dict(alpha=a,transfer_radius=radius,sampled_separation=min(x[2] for x in record))


def checks(form,X,Z,sz,h,d):
    # Nearest-neighbor operator identity from the Hamiltonian's off-diagonal matrix element.
    cmp = h*X/(4*tm.J)-(sz+d/(4*tm.J))*Z
    err = float(np.max(abs(cmp-form[0])))
    demand(err<1e-9,"bond identity")
    signs = np.where(form[0]>0,1.,-1.)
    f = form*signs[None,:]
    return dict(bond_error=err,f=f.T.tolist(),peak=(np.argmax(abs(f),axis=0)+1).tolist(),
                X=(X*signs).tolist(),Z=(Z*signs).tolist())


def infinite(d,D,rmax=32):
    """Connected product of centered Pauli Z/2 operators, projected at k=0."""
    h,q,state,m = tm.coexist(d,D)
    parts = tm.tangent(state,m,d,h)
    A,R,c = state
    H = matrix(parts,0)
    e,v = eigh(H,subset_by_index=[0,2])
    V = null_space(A.reshape(-1,D).T).reshape(-1,D,D)
    insert = np.stack([V@y.reshape(D,D) for y in v.T])
    unit = np.eye(D)
    o = (tm.Z-q["sz"])/2
    def left(x,o=1.):
        return sum((a.T@x@a)*t for a,t in zip(A,np.ones(2)*o))
    def right(x,o=1.):
        return sum((a@x@a.T)*t for a,t in zip(R,np.ones(2)*o))
    def at(x,y,o=1.):
        w = (x@(A*c)@y)*(np.ones(2)*o)[:,None,None]
        return np.einsum("ksij,sij->k",insert,w)
    inv = np.linalg.inv(np.eye(D*D)-tm.transfer(A)+np.outer(unit.ravel(),np.diag(c*c).ravel()))
    def tail(x):
        y = x-np.dot(c*c,np.diag(x))*unit
        return at((inv@y.ravel()).reshape(D,D),unit)
    Z = at(unit,unit,o)+tail(left(unit,o))
    z0 = v.T@probe(state,parts,1,np.diag(o))
    X = v.T@probe(state,parts,1,tm.X/2)
    demand(max(abs(Z-z0))<1.e-10,"uniform probe projection")
    ll = [unit,left(unit,o)]
    rr = [unit,right(unit,o)]
    rows = []
    for r in range(1,rmax+1):
        value = at(unit,rr[r],o)+at(ll[r],unit,o)+tail(left(ll[r],o))
        for j in range(1,r):
            value += at(ll[j],rr[r-j])
        rows.append(value)
        ll.append(left(ll[-1]))
        rr.append(right(rr[-1]))
    audit = checks(np.array(rows),X,Z,q["sz"],h,d)
    compare = continuation(parts,e)
    f = np.array(audit["f"])[1]
    rates = [{"range":[i,j],"rate":np.log(abs(f[i-1]/f[j-1]))/(j-i)}
             for i,j in ((5,9),(6,10),(7,11),(8,12),(9,13),(10,14))]
    return dict(d=d,D=D,h=h,energy=e.tolist(),ground_residual=q["res"],
                eigen_residual=float(np.linalg.norm(H@v-v*e)),source_error=float(max(abs(Z-z0))),
                **compare,**audit,rates=rates)


def finite(row):
    n,d,h = row["n"],row["delta"],row["h"]
    basis = Periodic(n)
    b,z,x = basis.block(0)
    H = diags(b+d*z,format="csr")-h*x.real
    seed = np.exp(-.3*z)*(1+.4*np.cos(np.arange(len(z))))
    e,v = eigsh(H,k=5,which="SA",tol=1e-13,v0=seed)
    order = np.argsort(e)[:4]
    e,v = e[order],v[:,order]
    demand(max(abs(e[1:]-e[0]-row["energies"][0][:3]))<1e-10,"spectrum recurrence")
    labels = np.arange(1<<n)
    least = labels.copy()
    a = labels
    for _ in range(n):
        a = ((a<<1)&((1<<n)-1))+(a>>(n-1))
        least = np.minimum(least,a)
    reps = labels[least==labels]
    bits = (reps[:,None]>>np.arange(n))&1
    demand(np.array_equal(bits.sum(axis=1),z),"diagonal weights")
    sz = 2*(v[:,0]**2@z)/n-1
    f = bits-(1+sz)/2
    Z = v[:,1:].T@(v[:,0]*z)/np.sqrt(n)
    X = v[:,1:].T@(x.real@v[:,0])/np.sqrt(n)
    form = []
    for r in range(1,n//2+1):
        measure = np.sum(f*np.roll(f,r,axis=1),axis=1)
        form.append(v[:,1:].T@(v[:,0]*measure)/np.sqrt(n))
    audit = checks(np.array(form),X,Z,sz,h,d)
    pair = np.array(audit["f"])[1]
    ratio = pair[-2]/pair[-1]
    return dict(n=n,d=d,h=h,energy=(e[1:]-e[0]).tolist(),
                eigen_residual=float(np.linalg.norm(H@v-v*e)),**audit,
                edge_ratio=ratio,edge_alpha=np.arccosh(ratio) if ratio>1 else None)


def run(path):
    info = tm.data_source(CODE_PROFILE,[path])
    ref = verified(path)
    demand(ref["passed"],"ring anchors")
    rings,packets = [],[]
    for d in FIELDS:
        for row in ref["rows"]:
            if row["delta"]==d and row["n"]>=10:
                x = finite(row)
                rings.append(x)
                print(d,"n",x["n"],x["peak"],x["edge_alpha"],flush=True)
        for D in DIMS:
            x = infinite(d,D)
            packets.append(x)
            print(d,"D",D,x["peak"],x["alpha"],x["rates"][2]["rate"],flush=True)
    demand(len(rings)==10 and len(packets)==8 and info==tm.data_source(CODE_PROFILE,[path]),
           "coverage or drift")
    return dict(**info,passed=True,finite=rings,infinite=packets,
                scope="Connected two-spin form factors and a continuation diagnostic. No scattering proof.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--poles",type=Path,default=RUN/"poles.json")
    parser.add_argument("--output",required=True,type=Path)
    args = parser.parse_args()
    write(args.output,run(args.poles))
