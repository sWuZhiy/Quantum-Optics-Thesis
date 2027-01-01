"""Transfer a strict finite-field gap from d=.398 and d=.3985."""
import argparse
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

from ft_tc_crossing_strip_low_grid import (SPEC, TAGS, node, digest, hashes, MODULES)
from ft_tc_crossing_strip_low_local import LOW
from ft_tc_crossing_strip_far import (MOD, END, MAX_X, START, FINISH, I, ONE, S, power,
                                      pm, fmt, demand, scaled, Jet, ZERO, P, write,
                                      contiguous, point, box, provenance, dot, jet,
                                      local_range, weights, enclose, SECTIONS)
from ft_tc_strong_window_bounds import exp, spectrum, square, tail, XMAX
from ft_tc_strong_window_cover import transform, compress
from ft_tc_upper_join import verified

CODE = tuple(dict.fromkeys((*MOD,*MODULES,"crossing_strip_low_far","crossing_strip_low_local",
                            "crossing_strip_shift","crossing_strip_fold_local")))


def transfer(beta):
    """Upper d curvature of log lambda(0) + beta*alpha*x, for each fixed beta,x."""
    d = Jet(LOW,ONE)
    a = d+point(".8")
    v,w = (-d*beta).exp(),(-a*beta/2).exp()
    u = 2*w/(1-v+((1-v)*(1-v)+4*w*w).sqrt())
    lam = 1+u*w
    J = lambda z:(1-(-z*beta).exp())/z
    alpha = (J(a)+2*u*w*J(d)+u*u*v*v*J(point(".8")-d))/(4*lam*lam*(1+u*u))
    log2 = lam.dd/lam.v-power(lam.d/lam.v,2)
    linear2 = alpha.dd*beta
    eps = power(I(LOW.hi-LOW.lo),2)/8
    gap = eps*(I(max(0,log2.hi))/MAX_X+I(max(0,linear2.hi)))
    return dict(alpha=alpha.v,log2=log2,z2=linear2,e=I(gap.hi))


def cross_norm(beta,x):
    """Sum of two nonconstant single-site traces, with fixed equal exterior spins."""
    loss = ZERO
    for energy,base in ((point(".8")+LOW,ZERO),(point(".8")-LOW,2*LOW)):
        # The negative-exponent term is no larger than the corresponding constant path.
        loss += (-base*beta).exp()*((beta*x/(4*energy)).exp()-1)
    return I(loss.hi)


def certify(spec,p,err,beta,z,price):
    """Test L(1-price*x)>ell separately on each x cell."""
    q = point(".24")*beta
    xmax = scaled(spec.schur)
    def visit(l,r,depth):
        x = I(l,r)
        loss = I(price.hi)*x
        L = (z*x).exp()
        if loss.hi>=S or L.lo<=0:
            return None
        target = L*loss
        if r<=xmax:
            W,H,U = [p[k].interval(x)+pm(err) for k in ("W","shift","trace")]
            det = (p["det"].interval(x)+pm(err))*power(x,2)
            gap = W/(2*q)
            rem = gap-target
            if min(t.lo for t in (W,H,U,det,rem))>0:
                norm = cross_norm(beta,x)
                margin = det/(U*W*H*H)-target*(1+norm/(gap*rem))
                if margin.lo>0:
                    return [dict(x=x.pair(),gap=fmt(rem.lo),schur=fmt(margin.lo))]
        ring = p["ring"].interval(x)+pm(err)-3*power(L,3)*loss
        if ring.lo>0:
            return [dict(x=x.pair(),ring=fmt(ring.lo))]
        if depth==10:
            return None
        m = (l+r)//2
        left = visit(l,m,depth+1)
        right = visit(m,r,depth+1) if left else None
        return left+right if right else None
    cells = []
    for l,r in ((MAX_X.lo,xmax),(xmax,END.hi)):
        part = visit(l,r,0)
        if not part:
            return None
        cells.extend(part)
    return cells



def budget(spec):
    real,imag,mod,k,B,gap,z = spectrum(spec)
    q,c = point(".24")*mod,point(".19")*mod
    end,R = point(spec.end),point(spec.schur)
    demand(0<R.lo<end.lo<=XMAX*S and spec.mode=="edge" and spec.label=="0.398","geometry")
    t = k*R.sqrt()/2
    m = (t.exp()+(-t).exp())/2-1
    b2,D = 4*m*B*B,2*m*B
    L,theta = exp(z*R),c*R
    W = 2*q*L+q*q*R+D*D/R
    C = square(L+theta)*(L+2*B)+(L+2*theta)*b2+D*b2
    G = W*C+2*q*square(D+theta)*b2
    ring = exp(3*z*end)+8*power(B,3)*exp(3*k*end.sqrt()/2)
    bounds = dict(W=W,shift=L+theta,trace=2*G,det=square(G/R),ring=ring)
    def err(major):
        return fmt(enclose(tail(spec.n,F(spec.rho),F(major,S),0)).hi)
    errors = dict(field=err(max(v.hi for v in bounds.values())),z0=err(z.hi))
    return dict(real=real.pair(),imag=fmt(imag.hi),kappa=fmt(k.hi),norm=fmt(B.hi),
                gap=fmt(gap.lo),z=fmt(z.hi),bounds={k:fmt(v.hi) for k,v in bounds.items()},
                errors=errors)


def read(status,raw):
    rec = verified(status)
    demand(rec["hashes"]==hashes() and rec["spec"]==SPEC._asdict() and rec["scale"]==S
           and rec["sha256"]==digest(raw) and rec["complete"]==SPEC.n and rec["phase"]=="complete"
           and rec["exit"]==0,"grid provenance")
    d = SPEC.degree
    sizes = [d+1,d+1,d+1,d-1,d+1,1,1]
    rows = []
    with gzip.open(raw,"rt",encoding="ascii") as stream:
        for i in range(SPEC.n):
            j,v = json.loads(next(stream))
            demand(i==j and len(v)==sum(sizes),"shape")
            if i in (0,127,SPEC.n-1):
                demand(v==node(i),"edge replay")
            rows.append([I(*cell) for cell in v])
        demand(not stream.read(),"unexpected data")
    cols = [compress(list(c)) for c in zip(*transform(rows))]
    i,out = 0,{}
    for key,size in zip((*TAGS,"z","f"),sizes,strict=True):
        out[key] = cols[i:i+size]
        i += size
    return out


def panel(mat):
    spec = SPEC
    mid,radius = spec.geometry()
    proof = budget(spec)
    err = {k:point(v) for k,v in proof["errors"].items()}
    data = {k:[jet(v) for v in mat[k]] for k in TAGS}
    def visit(l,r,depth=0):
        b = mid+radius*I(l,r)
        w = weights(l,r)
        z = dot(mat["z"][0],w)+pm(err["z0"])
        a = transfer(b)
        e = a["e"]
        tail = 16*a["alpha"]*a["alpha"]*END-1
        if tail.lo>0 and a["alpha"].lo>0 and z.lo>0:
            m = (l+r)//2
            center,half = weights(m,m),I(r-m)
            polys = {k:P([local_range(v,center,half) for v in series])
                     for k,series in data.items()}
            cells = certify(spec,polys,err["field"],b,z,e)
            if cells:
                return [dict(s=I(l,r).pair(),beta=b.pair(),tail=fmt(tail.lo),
                             **{k:v.pair() for k,v in a.items()},cells=cells)]
        demand(depth<14,"transport failed  "+str(b.pair()))
        m = (l+r)//2
        return visit(l,m,depth+1)+visit(m,r,depth+1)
    demand(END.pair()==point(spec.end).pair(),"panel geometry")
    rows = visit(-S,S)
    contiguous(rows,"s",-S,S)
    for row in rows:
        contiguous(row["cells"],"x",MAX_X.lo,END.hi)
        demand(scaled(row["tail"])>0 and box(row["alpha"]).lo>0,"tail")
        for cell in row["cells"]:
            if "ring" in cell:
                demand(scaled(cell["ring"])>0,"periodic margin")
            else:
                demand(box(cell["x"]).hi<=scaled(spec.schur) and
                       min(scaled(cell[k]) for k in ("gap","schur"))>0,"Schur margin")
    return dict(spec=spec._asdict(),proof=proof,rows=rows)



def previous(path):
    old = verified(path)
    group = old["panels"][:2]
    demand(old["passed"] and old["delta"][0]==fmt(LOW.hi) and old["x_min"]==fmt(MAX_X.lo)
           and [r["name"] for r in group]==list(SECTIONS[0]),"right anchor")
    out = []
    for panel_data in group:
        demand(panel_data["spec"]["label"]==fmt(LOW.hi),"anchor field")
        pieces = panel_data["rows"]
        contiguous(pieces,"s",-S,S)
        difference = min(box(t["e"]).lo-transfer(box(t["beta"]))["e"].hi for t in pieces)
        demand(difference>0,"anchor comparison")
        out.append(dict(panel=panel_data["name"],reserve=fmt(difference)))
    return out


def run(folder):
    files = [folder/"low"/"status.json",folder/"low"/"grid.jsonl.gz",folder/"far.json"]
    info = provenance(CODE,files)
    old = previous(files[2])
    demand(enclose(SPEC.b0).hi<=FINISH.inv().lo<START.inv().hi<=enclose(SPEC.b1).hi,
           "beta seams")
    result = panel(read(*files[:2]))
    print(len(result["rows"]),sum(len(r["cells"]) for r in result["rows"]),flush=True)
    demand(info["hashes"]==provenance(CODE,files)["hashes"],"source drift")
    return dict(**info,passed=True,delta=LOW.pair(),T=[".06",".166"],x_min=fmt(MAX_X.lo),
                left=result,right=old)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
