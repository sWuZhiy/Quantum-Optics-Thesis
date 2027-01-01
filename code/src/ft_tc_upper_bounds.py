"""Outward verification of the three Chebyshev domains for FT-TC.

See manuscript/theory/finite-t-upper-analytic.md. No grid or floating point
is used in this bound. The output bounds interpolation of exact node values,
not the separate interval propagation of their numerical enclosures.
"""
import argparse
from fractions import Fraction as Rat
import hashlib
import json
from pathlib import Path
import subprocess

from ft_tc_enclosure import I, S, ONE, ZERO, scaled, fmt

ROOT = Path(__file__).resolve().parents[2]
BLOCKS = {
    #  T0,T1,D0,D1, (nb,nd), (rb,rd), MF, Mfields, (xmax,R)
    "cap":  (".247",".26",".12",".304",(32,64),(14,"3.2"),10**6,(10**15,10**17),("1.2","1.25")),
    "arm":  (".185",".26",".30",".39",(64,32),("3.2",10),10**7,(10**20,10**20),("1.45","1.5")),
    "core": (".185",".247",".12",".30",(64,64),("3.2","3.2"),10**7,None,None),
}


def need(test, label):
    if not test:
        raise ArithmeticError(label)


def enclose(x):
    v = Rat(x)*S
    return I(v.numerator//v.denominator, -(-v.numerator//v.denominator))


def square(x):
    return x*x


def cos_lower(x):
    """Alternating Taylor sum through the negative term of degree ten."""
    need(0 <= x.lo <= x.hi < scaled("1.5"), "cosine range")
    term = acc = ONE
    for k in range(1,6):
        term = -term*x*x/((2*k-1)*(2*k))
        acc += term
    return acc


def spectral_bounds(beta, delta, r, axis, cap_extension):
    """Projector angle, eigenvalue isolation and the exponential L."""
    b0,b1 = map(enclose,beta)
    d0,d1 = map(enclose,delta)
    rb = rd = ZERO
    a, b = enclose((r+1/r)/2),enclose((r-1/r)/2)
    h = enclose(".8")
    if axis == "beta":
        mid, span = (b0+b1)/2, (b1-b0)/2
        b0,b1,rb = mid-a*span, mid+a*span, b*span
        phase = rb*(h+d1)
        ratio = rb/b0
    else:
        if cap_extension:
            b1 = enclose(".246").inv()
        mid, span = (d0+d1)/2, (d1-d0)/2
        d0,d1,rd = mid-a*span, mid+a*span, b*span
        phase = b1*rd
        ratio = rd/(mid*mid-square(a*span)).sqrt()
        need(ratio.hi < S and phase.hi < scaled("1.21"), "angular cap")
        pm = enclose("1.21")
        need(cos_lower(pm).lo > (-pm).exp().hi, "cosine chord")
    need(min(b0.lo,d0.lo)>0 and d1.hi<scaled(".8"),"real domain")
    X = b0*d0
    v = (-X).exp()
    w = (-b0*(h+d0)/2).exp()
    y = ratio*X/(X.exp()-1)
    alpha = y*(1-y*y/3+y*y*y*y/5)
    if axis == "beta":
        need((alpha+phase).hi < scaled("1.56"), "leading eigenvalue")
    angle = alpha + phase/2
    cos = cos_lower(angle)
    need(cos.lo>0, "discriminant sector")
    proj = ((1+1/cos)/2).sqrt()
    gap = cos.sqrt()*(1-v)/(1+w)
    need(gap.lo > 0, "gap")
    c0 = h+d0
    # |beta|^2 (J_0 + |w|) with J_0 <= 1 / (Re beta * c0).
    z = proj*((b1+rb*rb/b0)/c0 + 16*(-enclose(2)).exp()/(c0*c0)+rb*rb*w)/4
    return dict(beta_min=b0, beta_max=b1, beta_im=rb, delta_min=d0, delta_max=d1,
                delta_im=rd, v=v, w=w, phase=phase, alpha=alpha, sector_cos_min=cos,
                gap_min=gap, projection=proj, z=z, a=z/b0, A=1+w)


def circle(u, R):
    """All the matrix estimates at |x|=R, using |lambda_bar| >= 1."""
    q = enclose("1.35")
    theta = enclose(".65")*R
    w = u["beta_max"]*R.sqrt()/2
    m = (w.exp()+(-w).exp())/2-1
    b2,d = 4*m, 2*m
    ell = (u["z"]*R).exp()
    W = 2*q*ell+q*q*R+d*d/R
    C = square(ell+theta)*(ell+u["A"])+(ell+2*theta)*b2+d*b2
    G = W*C+2*q*b2*square(d+theta)
    return dict(R=R, u=m, L=ell, W=W, shift=ell+theta, C=C, G=G, trace=2*G)


def show(bounds):
    return {key:fmt(v.lo if key.endswith("_min") else v.hi) for key,v in bounds.items()}


def axis_check(name, axis, beta, delta, r, mf, field_max, field_range):
    u = spectral_bounds(beta,delta,r,axis,name=="cap")
    inner = circle(u,enclose(".04"))
    g2 = square(inner["G"])
    inner["F"] = g2/(square(enclose("2.7")*inner["R"])*u["gap_min"]*u["beta_min"])
    need(inner["F"].hi < mf*S,"quartic bound")
    out = dict(radius=str(r), limits=show(u), small=show(inner))
    if field_range:
        x,R = map(enclose,field_range)
        need(x.hi<R.lo, "circle radius")
        outer = circle(u,R)
        outer["H"] = square(outer["G"])/(R*R*(R-x))
        if name == "arm":
            outer["ring"] = (3*u["z"]*x).exp()+8*(3*u["beta_max"]*x.sqrt()/2).exp()
        need(max([outer[k].hi for k in outer]+[u["a"].hi]) < field_max*S, "field bound")
        out["field"] = show(outer)
    return out


def tail(n,r,m,j=0):
    ratio = Rat(n+1,n)**(2*j)/r
    need(ratio < 1, "geometric tail")
    return 4*m*n**(2*j)/(r**n*(1-ratio))


def panel(name, config):
    t0,t1,d0,d1,shape,radii,mf,mv,xrange = config
    nb,nd = shape
    rb,rd = map(Rat,radii)
    b0,b1 = 1/Rat(t1),1/Rat(t0)
    gb,gd = 2/(b1-b0),2/(Rat(d1)-Rat(d0))
    parts = {}
    for i,(axis,r) in enumerate(zip(("beta","delta"),(rb,rd))):
        parts[axis] = axis_check(name,axis,(b0,b1),(d0,d1),r,mf,mv[i] if mv else None,xrange)
    eb,ed = tail(nb,rb,mf),tail(nd,rd,mf)
    limits = {"F":"1e-20","F_beta":"1e-16","F_delta":"1e-16","F_delta_delta":"1e-13"}
    errors = dict(F=ed+2*nd*eb, F_beta=gb*(tail(nb,rb,mf,1)+2*nb**3*ed),
                  F_delta=gd*(tail(nd,rd,mf,1)+2*nd**3*eb),
                  F_delta_delta=gd*gd*(tail(nd,rd,mf,2)+2*nd**5*eb))
    if mv:
        limits["field"] = "1e-12" if name=="cap" else "1e-9"
        errors["field"] = tail(nd,rd,mv[1])+2*nd*tail(nb,rb,mv[0])
    if name=="cap":
        s = (2/Rat(".246")-b0-b1)/(b1-b0)
        k = Rat("1.8")
        need(1<s<(k+1/k)/2, "extrapolation range")
        parts["extrapolation"] = {"s_max":str(s),"growth":str(k)}
        limits["extended_field"] = "1e-10"
        errors["extended_field"] = tail(nd,rd,mv[1])+2*nd*tail(nb,rb/k,mv[0])
    for key,value in errors.items():
        need(0<value<Rat(limits[key]),key+" budget")
    return dict(bounds=[t0,t1,d0,d1],grid=shape,RF=mf,field_bounds=mv,x_R=xrange,
                axis=parts,error_upper=show({k:enclose(v) for k,v in errors.items()}),budget=limits)


def evaluate():
    source = Path(__file__).resolve()
    files = [source,source.with_name("ft_tc_enclosure.py")]
    return dict(seed=None, J="-0.2",omega="1",q="1.35",c=".65",
                base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                hashes={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in files}, panels={k:panel(k,v) for k,v in BLOCKS.items()})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",required=True,type=Path)
    target = ap.parse_args().output
    if target.exists():
        raise FileExistsError(target)
    data = evaluate()
    for k,row in data["panels"].items():
        print(k,row["error_upper"])
    target.parent.mkdir(parents=True,exist_ok=True)
    with target.open("x",encoding="utf-8",newline="\n") as output:
        json.dump(data,output,indent=2,allow_nan=False)
        output.write("\n")
