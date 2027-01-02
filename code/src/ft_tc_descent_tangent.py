"""Uniform one-site matrix product state for the equilibrium spin pressure and its lowest excitation."""
import os

if __name__ == "__main__":
    for k in ("MKL_NUM_THREADS","BLIS_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS"):
        os.environ[k] = "1"
import argparse
from pathlib import Path
import scipy
import numpy as np
from ft_tc_scale_field import provenance
from ft_tc_global_report import write, ROOT
from scipy.linalg import eigh, svd, null_space
from scipy.sparse.linalg import eigsh

MODULES = ("descent_tangent","scale_field","global_report")
J = -.2
Z = np.array([-1.,1.])
X = np.array([[0.,1.],[1.,0.]])


def check(test, hint):
    if not test:
        raise ArithmeticError(hint)


def vec(a):
    return a.reshape(-1)


def transfer(A):
    return sum(np.kron(a.T,a.T) for a in A)


def env(A,c,o):
    # The density is used to fix the additive constant, not to invert the Schmidt weights.
    eye = np.eye(len(c))
    z = sum(t*a.T@a for a,t in zip(A,Z))
    f = sum(a.T@(b+J*t*z@a) for a,b,t in zip(A,np.einsum('st,tij->sij',o,A),Z))
    mat = np.eye(len(c)**2)-transfer(A)+np.outer(vec(eye),vec(np.diag(c*c)))
    w = np.linalg.solve(mat,vec(f)).reshape(eye.shape)
    e = c**2 @ np.diag(w)
    return .5*(w+w.T)-e*eye,z,e


def lowest(K,start):
    K = .5*(K+K.conj().T)
    if len(K) < 165 or (len(K) < 280 and np.iscomplexobj(K)):
        w,v = eigh(K,subset_by_index=[0,0])
    else:
        w,v = eigsh(K,k=1,tol=1e-14,which="SA",v0=vec(start))
    y = v[:,0]
    return np.copysign(1.,np.real(y.conj()@vec(start)))*y.reshape(start.shape),w[0]


def polar(x):
    l,_,r = svd(x,full_matrices=False)
    return l @ r


def seed(D):
    rng = np.random.default_rng(1807)
    Q = np.linalg.qr(rng.normal(size=(2*D,D)))[0].reshape(2,D,D)
    return Q,Q.transpose(0,2,1),np.full(D,1/np.sqrt(D))


def matrices(state,d,h):
    A,R,c = state
    o = .5*(d*np.diag(Z)-h*X)
    Hl,Zl,el = env(A,c,o)
    Hr,Zr,er = env(R.transpose(0,2,1),c,o)
    D = len(c)
    I = np.eye(D)
    left = np.kron(Hl,I)
    right = np.kron(I,Hr)
    Kc = left + right + J*np.kron(Zl,Zr)
    K = np.kron(np.eye(2),left+right)
    K += np.kron(o,np.eye(D**2))
    K += J*np.kron(np.diag(Z),np.kron(Zl,I)+np.kron(I,Zr))
    return K,Kc,(Hl,Zl,Hr,Zr,el,er)


def step(state,d,h):
    A,R,c = state
    D = len(c)
    K,Kc,m = matrices(state,d,h)
    B,u = lowest(K,A*c)
    L,w = lowest(Kc,np.diag(c))
    U,s,V = svd(L)
    a = polar(B.reshape(2*D,D)) @ (U@V).T
    r = (U@V).T @ polar(B.transpose(1,0,2).reshape(D,-1))
    a = a.reshape(2,D,D)
    r = r.reshape(D,2,D).transpose(1,0,2)
    err = max(np.linalg.norm(a@L-B),np.linalg.norm(L@r-B),
              np.linalg.norm(A*c-B),np.linalg.norm(np.diag(c)-L))
    return (U.T@a@U,V@r@V.T,s),err,u-w


def ground(d,h,D,state=None,tol=1e-13,maxiter=140):
    if state is None:
        state = seed(D)
    for i in range(maxiter):
        state,err,_ = step(state,d,h)
        if err < tol:
            break
    check(err < tol,(D,i,d,h,"ground",err))
    A,R,c = state
    K,Kc,m = matrices(state,d,h)
    Hl,Zl,Hr,Zr,el,er = m
    ac = vec(A*c)
    zc = vec(np.diag(c))
    sz = np.sum((A[1]*c)**2)-np.sum((A[0]*c)**2)
    sx = 2*np.sum((A[0]*c)*(A[1]*c))
    zz = np.sum(Zl*Zr*np.outer(c,c))
    e = J*zz+.5*(d*sz-h*sx)
    res = max(np.linalg.norm(A*c-c[:,None]*R),np.linalg.norm(K@ac-(ac@K@ac)*ac),
              np.linalg.norm(Kc@zc-(zc@Kc@zc)*zc),abs(el-e),abs(er-e))
    check(res < max(tol*100,1e-11),(D,d,h,"residual",res))
    return dict(e=e,sx=sx,sz=sz,zz=zz,steps=i+1,res=res,last=c[-1],
                p=-e+J-d/2,f=h*sx/4-(-e+J-d/2)),state,m


def join(A,n):
    out = A
    for _ in range(n-1):
        out = (out[:,None] @ A[None,:]).reshape(-1,*A.shape[1:])
    return out


def tangent(state,m,d,h,n=1):
    """Left gauge n-site insertion. Block momentum is n times physical momentum."""
    A,R,c = state
    Hl,Zl,Hr,Zr,el,er = m
    # There are n+1 bonds touching the block. Center both semi-infinite energies.
    e = n*(el+er)/2 + J*np.sum(Zl*Zr*np.outer(c,c))
    D = len(c)
    o = .5*(d*np.diag(Z)-h*X)
    local = o
    for i in range(1,n):
        local = np.kron(local,np.eye(2))+np.kron(np.eye(2**i),o)
        local += J*np.diag(np.tile(np.kron(Z,Z),2**(i-1)))
    zl,zr = np.repeat(Z,2**(n-1)),np.tile(Z,2**(n-1))
    A,R = join(A,n),join(R,n)
    D0 = (2**n-1)*D
    V = null_space(A.reshape(-1,D).T).reshape(-1,D,D0)
    K = np.kron(np.eye(D0),Hr-e*np.eye(D))
    M = np.zeros((D**2,D**2))
    Ni = np.zeros((D**2,D0*D))
    Ne = np.zeros_like(Ni.T)
    T1 = np.zeros_like(K)
    cm = sum(t*v.T@a for t,v,a in zip(zr,V,A))
    a1 = Hl@A+np.einsum("st,tij->sij",local,A)+J*zl[:,None,None]*(Zl@A)
    lm = sum(v.T@b for v,b in zip(V,a1))
    for t,y,a,r,v,b in zip(zl,zr,A,R,V,np.einsum("st,tij->sij",local,V)):
        K += np.kron(v.T@(Hl@v+b+J*t*Zl@v),np.eye(D))+J*y*np.kron(v.T@v,Zr)
        u = lm+J*t*cm
        T1 += np.kron(v.T@u.T,r.T)
        Ni += np.kron(a.T@u.T,r.T)
        M += np.kron(a.T,r.T)
        Ne += np.kron(v.T,r.T)
    zc = vec(np.diag(c))
    check(np.linalg.norm(Ne@zc) < 1e-11,"insertion gauge")
    P = np.eye(D*D)-np.outer(zc,zc)
    return K,T1,P@M@P,P@Ni,Ne@P


def gap(parts,k=0.):
    K,T1,M,Ni,Ne = parts
    z = np.exp(1j*k) if k else 1.
    W = z*T1+z*z*Ne@np.linalg.solve(np.eye(len(M))-z*M,Ni)
    H = K+W.T+W.conj()
    y = np.sin(np.arange(len(K))+.5)
    v,w = lowest(H,y)
    return float(w),float(np.linalg.norm(H@v-w*v))


def coexist(d,D,h0=.654,tol=1e-13):
    """Positive stationary x at T=0, near the ordered solution. No global test."""
    h = h0
    hprev,fprev = h-.001,None
    state = None
    for step_id in range(12):
        q,state,m = ground(d,h,D,state,tol)
        if abs(q["f"]) < tol/4:
            return h,q,state,m
        slope = (q["f"]-fprev)/(h-hprev) if fprev is not None else -.057
        hprev,fprev = h,q["f"]
        h -= fprev/slope
    raise ArithmeticError("no root")


def probe(d,D,h0=.654,dx=.0002,dk=.01,tol=1e-13,n=1):
    h,q,state,m = coexist(d,D,h0,tol)
    x = h*h
    rows = []
    def collect(y,q,s,m):
        t = tangent(s,m,d,y,n)
        sp = [gap(t,k*dk*n) for k in (0,1,2)]
        g,g1,g2 = (v for v,r in sp)
        a = (16*(g1-g)-(g2-g))/(12*dk**2)
        c4 = ((g2-g)-4*(g1-g))/(12*dk**4)
        return dict(h=y,**q,gap=g,a=a,c4=c4,exc_res=max(r for _,r in sp))
    rows.append(collect(h,q,state,m))
    for j in (1,-1,2,-2):
        y = np.sqrt(x+j*dx)
        rows.append(collect(y,*ground(d,y,D,state,tol)))
    def slope(key):
        return (8*(rows[1][key]-rows[2][key])-(rows[3][key]-rows[4][key]))/(12*dx)
    b = -x*slope('gap')
    b2 = -.5*x*(rows[1]["gap"]-rows[2]["gap"])/dx
    kappa = -x*slope("f")/q["p"]
    a = rows[0]["a"]
    L = 1-kappa+.5*x*slope("a")/a
    return dict(delta=d,D=D,block=n,dx=dx,dk=dk,h=h,x=x,P=q["p"],g=.25*h/np.sqrt(q["p"]),
                gap=rows[0]["gap"],a=a,c4=rows[0]["c4"],ax=slope("a"),
                kappa=kappa,L=L,B=b,B2=b2,rows=rows)


def data_source(modules, files=()):
    data = provenance(modules,files)
    data.update(seed=1807,numpy=np.__version__,scipy=scipy.__version__,threads=1)
    return data


def calibration(D):
    # Paramagnetic Jordan-Wigner point. Shifted spin energy p uses the d=0 aligned state.
    d,h = 0.,.8
    q,s,m = ground(d,h,D)
    nodes = np.linspace(0,np.pi,25)
    levels = np.sqrt(h*h+.16-.8*h*np.cos(nodes))
    g = tangent(s,m,d,h)
    data = [gap(g,k) for k in nodes]
    e = -.5*np.sqrt(h*h+.16-.8*h*np.cos(np.arange(4096)*(np.pi/2048))).mean()
    err = np.max(abs(np.array(data)[:,0]-levels))
    check(err<1e-7 and abs(q["e"]-e)<1e-7,"analytic check")
    return dict(D=D,d=d,h=h,energy=q,absolute=abs(q["e"]-e),sup=err,k=nodes.tolist(),
                analytic=levels.tolist(),observed=data)


def fixed(h,d,D,step):
    # Repeat the field derivative without solving coexistence. Meant to expose drift.
    def solve(x):
        y = np.sqrt(x)
        q,s,m = ground(d,y,D)
        return gap(tangent(s,m,d,y))[0],q["f"]
    x = h*h
    tab = [solve(x+i*step) for i in (0,1,-1,2,-2)]
    b = -x*(8*(tab[1][0]-tab[2][0])-tab[3][0]+tab[4][0])/(12*step)
    return dict(delta=d,D=D,h=h,dx=step,samples=tab,B=b)


def run():
    info = data_source(MODULES)
    checks = [calibration(j) for j in (4,10)]
    out = []
    for D,n in [(k,1) for k in (3,4,5,6,7,8,10,12,14,16,18)]+[
            (4,2),(6,2),(8,2),(10,2),(12,2),(4,3),(6,3),(8,3),(10,3)]:
        r = probe(.147693,D,n=n)
        out.append(r)
        print("center",D,n,r["B"],flush=True)
    boundaries = []
    for D,n,dx,dk in [(6,1,.0002,.01),(8,1,.0002,.01),(10,1,.0004,.02),
                       (10,1,.0002,.01),(10,1,.0001,.005),(12,1,.0002,.01),
                       (16,1,.0002,.01),(8,2,.0002,.01),(10,2,.0002,.01),
                       (8,3,.0002,.01)]:
        a = probe(.1476930,D,dx=dx,dk=dk,n=n)
        b = probe(.1476931,D,dx=dx,dk=dk,n=n)
        slope = (b["B"]-a["B"])/1.e-7
        root = a["delta"]-a["B"]/slope
        check(a["B"]<0<b["B"] and 1.5<slope<1.6,"edge")
        boundaries.append(dict(low=a,high=b,secant=slope,estimated_zero=root,
                               exponential=a["gap"]*a["L"]/slope))
        print("edge",D,n,dx,root,flush=True)
    old = fixed(.65424078,.1476931,10,.0002)
    check(old["B"]<0,"retuned comparison")
    line = []
    for d in (.125,.140,.145,.147,.1475,.14768,.14775,.148,.15,.16,.175,.2,
              .225,.25,.275,.3,.325,.35,.375,.38):
        h = np.interp(d,[.125,.15,.175,.22,.3,.35,.38],[.67,.65,.63,.58,.45,.35,.224])
        for D in (5,7,9):
            a = probe(d,D,h)
            line.append(a)
            print(d,D,a["B"],flush=True)
    check(min(r["kappa"] for r in out+line)>0,"stationary stiffness")
    check(max(t["exc_res"] for r in out+line for t in r["rows"])<1e-10,"excitation residual")
    check(info==data_source(MODULES),"source drift")
    return dict(**info,passed=True,calibration=checks,convergence=out,boundary=boundaries,
                fixed=old,line=line,scope="Infinite-chain variational dispersion at a positive "
                "stationary point. No certified excitation error or global thermal conclusion.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
