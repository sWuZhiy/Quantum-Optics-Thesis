"""Rigorous all-field optimization of the zero-temperature ring pressure near a gap turn."""
import argparse
from math import lcm
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from ft_tc_upper_join import verified
from ft_tc_descent_gap import Doublet, point
from ft_tc_threshold_gas_spectrum import (source, CODE, RUN, REF_H, REF_D, symmetric,
                                          SIZES, F, write, demand)

CODE_ZERO = CODE+("upper_join","scaleup_field_gap","descent_gap","threshold_gas_zero")
AXES = {
    10: (".14769",".14780",".14787",".1478737",".1478738",".147874",".14789",".14795",".148"),
    12: (".14769",".1476959",".147696",".147697",".14770",".14772",".14780",".14787",".148")
}
U = 10**45
RADIUS = F(1,10**6)
HRAD = F(1,10**24)
ERROR = F(1,10**19)
COST = F(1,10**18)


def exact_pair(block,d,h):
    """Rational witnesses for eigenvalues and the first two derivatives of the ground level.

    Candidate eigenvectors use a reduced inverse proposed by LAPACK. All residuals
    are in the integer orbit coordinates, with the diagonal metric m.
    """
    vals,vecs = np.linalg.eigh(block.ham(d,h))
    den = lcm(5,d.denominator,2*h.denominator)
    diagonal = [w*2*(den//5)+z*int(d*den) for w,z in zip(block.walls,block.up)]
    off = int(h*den/2)

    def dot(x,y):
        return sum(i*j*k for i,j,k in zip(x,y,block.m))

    def flip(x):
        return [sum(a*x[j] for j,a in row) for row in block.links]

    def round_vec(y):
        return [round(float(v)*U) for v in y/block.root]

    def reduced(j,v,s):
        y = vecs.T @ (block.root*np.array([z/s for z in v]))
        y[j] = 0.
        inv = vals-vals[j]
        inv[j] = 1.
        return round_vec(vecs @ (y/inv))

    pairs = []
    for j in (0,1):
        v = round_vec(vecs[:,j])
        for it in range(4):
            fv = flip(v)
            av = [a*b-off*c for a,b,c in zip(diagonal,v,fv)]
            norm = dot(v,v)
            numer = dot(v,av)
            res = [norm*a-numer*b for a,b in zip(av,v)]
            scale = norm*den
            if it<3:
                dv = reduced(j,res,scale*U)
                v = [a-b for a,b in zip(v,dv)]
        demand(U**2*99<100*norm<101*U**2,"norm")
        demand(dot(res,res)*10**70 < scale**2*norm,"eigen residual")
        energy = F(numer,scale)
        mu = F(dot(v,fv),2*norm)
        pairs.append((energy,mu))
        if j:
            continue
        # (H-E0)w = (V-mu)v, (v,w)=0. Exact defect, approximate correction.
        s = lcm(den,energy.denominator,2,mu.denominator)
        w = [0]*len(v)
        for it in range(4):
            fw = flip(w)
            res = [(s//den)*(a*b-off*c) - int(s*energy)*b - (s//2)*p + int(s*mu)*q
                   for a,b,c,p,q in zip(diagonal,w,fw,fv,v)]
            if it<3:
                dw = reduced(j,res,s*U)
                w = [a-b for a,b in zip(w,dw)]
                comp = dot(v,w)
                w = [a-(b*comp//norm) for a,b in zip(w,v)]
        demand(dot(w,w)<900*norm and abs(dot(v,w))*10**34<norm,"response vector")
        demand(dot(res,res)*10**68 < s*s*norm,"response residual")
        response = F(dot(fv,w),norm)
    (e0,m0),(e1,m1) = pairs
    n = block.n
    P = -e0/n
    f = h*m0/(2*n)-P
    fp = (h*response-m0)/(2*n)
    return dict(energy=e0,first=e1,P=P,F=f,fp=fp,gap=e1-e0,
                B=h*(m1-m0)/2,kappa=-h*fp/(2*P))


def bernstein(block,d,m,left,right):
    """Positive definiteness of one Bernstein matrix by a strict Z-matrix witness."""
    # Congruence by diag(1/h,1,...), followed by division of each row by its orbit size.
    n = block.n
    q = n*m
    diag = [q]+[w*F(2,5)+z*d+q*left*right
                for w,z in zip(block.walls[1:],block.up[1:])]
    step = (left+right)/4
    den = lcm(2,step.denominator,*(p.denominator for p in diag))
    g = -block.a*float(step)
    g[0,:] = -.5*block.a[0,:]
    g[:,0] = -.5*block.a[:,0]
    np.fill_diagonal(g,list(map(float,diag)))
    # A single spin flip changes the up count, hence never joins equal orbit labels.
    try:
        x = np.linalg.solve(g,np.ones(len(g)))
    except np.linalg.LinAlgError:
        return False
    if np.min(x)<=0 or not np.isfinite(x).all():
        return False
    w = [round(float(v)*U) for v in x/np.max(x)]
    if min(w)<=0:
        return False
    off = int(den*step)
    return all(int(diag[i]*den)*w[i]>
               sum((off if i and j else den//2)*a*w[j] for j,a in edges)
               for i,edges in enumerate(block.links))


def global_zero(block,d,h,m):
    """Adaptive partition outside the local stationary interval."""
    def check(a,b):
        return bernstein(block,d,m,a,b)

    def split(a,b,depth):
        demand(depth<48,"Bernstein cover depth")
        if check(a,b):
            return 1,depth
        c = (a+b)/2
        demand(check(c,c),"failed shared endpoint")
        la,da = split(a,c,depth+1)
        lb,db = split(c,b,depth+1)
        return la+lb,max(da,db)

    rows = []
    for a,b in ((F(0),h-RADIUS),(h+RADIUS,F(2))):
        demand(check(a,a) and check(b,b),"failed outer endpoints")
        k,depth = split(a,b,0)
        rows.append(dict(interval=[str(a),str(b)],leaves=k,depth=depth))
    return rows


def locate(n,d,t):
    block = symmetric(n)
    demand(F(".146")<=d<=F(".150"),"coverage")
    h = F(round(point(Doublet(n),float(d))["h"]*10**15),10**15)
    for it in range(3):
        q = exact_pair(block,d,h)
        if it<2:
            h = F(round((h-q['F']/q['fp'])*10**32),10**32)
    demand(F(".654")<h<F(".655"),"field range")
    # Weyl for the raw Hamiltonian, prior to centering its d derivative.
    lower = t-n*(abs(h-REF_H)/2+abs(d-REF_D))
    demand(lower-q['first']>F(".041"),"third eigenvalue")
    demand(F(".501")<q["gap"]<F(".539") and F(".11")<q['P']<F(".12"),"local data")
    demand(abs(q["F"])<F(1,10**26) and F("-.030")<q["fp"]<F("-.025"),"stationary")
    demand(F(".07")<q["kappa"]<F(".09") and abs(q["B"])<F(".0005"),"local shape")
    # Denominator 1e17 is deliberately short: all excluded locations have
    # R below this rational number, with a margin for the true maximum.
    m = F(int((q['P']/h**2)*10**17)-1,10**17)
    demand(m>F(".25") and q['P']/h**2>m+2*COST,"outside gap")
    cover = global_zero(block,d,h,m)
    record = {k:str(F(round(v*10**32),10**32)) for k,v in q.items()}
    return dict(n=n,delta=str(d),h=str(h),**record,E2_lower=str(lower),
                m_outside=str(m),cover=cover)


def run(sp):
    info = source(CODE_ZERO,[sp])
    doc = verified(sp)
    demand(doc["passed"] and F(doc["h"])==REF_H and F(doc["delta"])==REF_D,"spectrum reference")
    rows = []
    for n,x in zip(SIZES,doc["rings"],strict=True):
        level,unif = x["reference"],x["uniform"]
        demand(n==level["n"]==unif["n"] and F(unif["gap"])>F(".25"),"spectrum")
        for d in AXES[n]:
            row = locate(n,F(d),F(level["energy"]))
            print(n,d,"B",float(F(row["B"])),"cover",sum(z["leaves"] for z in row["cover"]),flush=True)
            rows.append(row)
    demand(info==source(CODE_ZERO,[sp]),"source drift")
    return dict(**info,passed=True,radius=str(RADIUS),h_err=str(HRAD),shape_err=str(ERROR),
                R_margin=str(COST),vectors=U,rows=rows,
                scope="Full h optimization for the ring energies. P, gap, B and kappa at h0 use shape_err.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectrum",type=Path,default=RUN/"spectrum.json")
    parser.add_argument("--output",required=True,type=Path)
    args = parser.parse_args()
    write(args.output,run(args.spectrum))
