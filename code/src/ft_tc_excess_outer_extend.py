"""Asymmetric endpoint margins for the extension towards Delta=0.39."""
import argparse
from fractions import Fraction as F
from pathlib import Path

from ft_tc_excess_outer_far import (CODE as SHARED, OLD, TAGS, END, I, ONE, S,
    power, pm, fmt, demand, scaled, Jet, ZERO, P, write, contiguous, point, box, provenance,
    dot, jet, local_range, weights, enclose, exp, spectrum, square, tail, XMAX, read_grid)

CODE = (*SHARED,"excess_outer_extend")
ANCHOR = {"0.3975":".", "0.395":"d395", "0.39":"d390"}


def transfer(beta,delta):
    """Upper d curvature of log lambda(0) + beta*alpha*x, for each fixed beta,x."""
    d = Jet(delta,ONE)
    a = d+point(".8")
    v,w = (-d*beta).exp(),(-a*beta/2).exp()
    u = 2*w/(1-v+((1-v)*(1-v)+4*w*w).sqrt())
    lam = 1+u*w
    J = lambda z:(1-(-z*beta).exp())/z
    alpha = (J(a)+2*u*w*J(d)+u*u*v*v*J(point(".8")-d))/(4*lam*lam*(1+u*u))
    log2 = lam.dd/lam.v-power(lam.d/lam.v,2)
    linear2 = alpha.dd*beta
    eps = power(I(delta.hi-delta.lo),2)/8
    return alpha.v, eps*I(max(0,log2.hi)), eps*I(max(0,linear2.hi))


def cross_norm(beta,x,delta):
    """Sum of two nonconstant single-site traces, with fixed equal exterior spins."""
    loss = ZERO
    for energy,base in ((point(".8")+delta,ZERO),(point(".8")-delta,2*delta)):
        # The negative-exponent term is no larger than the corresponding constant path.
        loss += (-base*beta).exp()*((beta*x/(4*energy)).exp()-1)
    return I(loss.hi)


def certify(spec,p,err,beta,z,delta,ex,ey,factor,xmin):
    """Test L(1-factor*(ex+ey*x))>ell on each cell."""
    q = point(".24")*beta
    xmax = scaled(spec.schur)
    def visit(l,r,depth):
        x = I(l,r)
        loss = factor*(ex+ey*x)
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
                norm = cross_norm(beta,x,delta)
                margin = det/(U*W*H*H)-target*(1+norm/(gap*rem))
                if margin.lo>0:
                    return [dict(x=x.pair(),gap=fmt(rem.lo),schur=fmt(margin.lo))]
        ring = p["ring"].interval(x)+pm(err)-3*power(L,3)*loss
        if ring.lo>0:
            return [dict(x=x.pair(),ring=fmt(ring.lo))]
        if depth==12:
            return None
        m = (l+r)//2
        left = visit(l,m,depth+1)
        right = visit(m,r,depth+1) if left else None
        return left+right if right else None
    cells = []
    for l,r in ((xmin.lo,xmax),(xmax,END.hi)):
        part = visit(l,r,0)
        if not part:
            return None
        cells.extend(part)
    return cells



def budget(spec):
    real,imag,mod,k,B,gap,z = spectrum(spec)
    q,c = point(".24")*mod,point(".19")*mod
    end,R = point(spec.end),point(spec.schur)
    demand(0<R.lo<end.lo<=XMAX*S and spec.mode=="edge" and F(".39")<=F(spec.label)<=F(".3975"),"geometry")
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


def panel(spec,mat,delta,xmin,factor,stop):
    mid,radius = spec.geometry()
    proof = budget(spec)
    err = {k:point(v) for k,v in proof["errors"].items()}
    data = {k:[jet(v) for v in mat[k]] for k in TAGS}
    def visit(l,r,depth=0):
        b = mid+radius*I(l,r)
        w = weights(l,r)
        z = dot(mat["z"][0],w)+pm(err["z0"])
        a,ex,ey = transfer(b,delta)
        tail = 16*a*a*END-1
        if tail.lo>0 and a.lo>0 and z.lo>0:
            m = (l+r)//2
            center,half = weights(m,m),I(r-m)
            polys = {k:P([local_range(v,center,half) for v in series])
                     for k,series in data.items()}
            cells = certify(spec,polys,err["field"],b,z,delta,ex,ey,factor,xmin)
            if cells:
                return [dict(s=I(l,r).pair(),beta=b.pair(),tail=fmt(tail.lo),
                             alpha=a.pair(),ex=fmt(ex.hi),ey=fmt(ey.hi),cells=cells)]
        demand(depth<10,"transport failed  "+str(b.pair()))
        m = (l+r)//2
        return visit(l,m,depth+1)+visit(m,r,depth+1)
    demand(END.pair()==point(spec.end).pair(),"panel geometry")
    end = scaled(stop)
    demand(-S<end<=S,"inverse temperature")
    rows = visit(-S,end)
    contiguous(rows,"s",-S,end)
    for row in rows:
        contiguous(row["cells"],"x",xmin.lo,END.hi)
        demand(scaled(row["tail"])>0 and box(row["alpha"]).lo>0,"tail")
        for cell in row["cells"]:
            if "ring" in cell:
                demand(scaled(cell["ring"])>0,"periodic margin")
            else:
                demand(box(cell["x"]).hi<=scaled(spec.schur) and
                       min(scaled(cell[k]) for k in ("gap","schur"))>0,"Schur margin")
    return dict(spec=spec._asdict(),proof=proof,factor=factor.pair(),rows=rows)



def endpoint_factors(label):
    """If sqrt(a)+sqrt(b)=2, (1-u)a+ub >= 4u(1-u) on [0,1]."""
    t = point(label)
    demand(0<t.lo<=t.hi<2*S and t.lo==t.hi,"margin split")
    return t*t,(2-t)*(2-t)


def run(folder, delta, cut, label, stop):
    demand(delta.lo<delta.hi and scaled(".016")<=scaled(cut)<scaled(".3"),"window")
    specs = [OLD._replace(label=k) for k in delta.pair()]
    files = [[folder/ANCHOR[k]/name for name in ("grid.json","nodes.json.gz")]
             for k in delta.pair()]
    source = sum(files,[])
    info = provenance(CODE,source)
    results = []
    for spec,paths,factor in zip(specs,files,endpoint_factors(label),strict=True):
        demand(F(spec.b0)==6 and F(spec.b1)==F(50,3),"temperature")
        result = panel(spec,read_grid(*paths,spec),delta,point(cut),factor,stop)
        print(spec.label,len(result["rows"]),flush=True)
        results.append(result)
    demand(info["hashes"]==provenance(CODE,source)["hashes"],"source drift")
    return dict(**info,passed=True,delta=delta.pair(),T=[str(1/(F(34,3)+F(16,3)*F(stop))),"1/6"],x_min=cut,
                left=results[0],right=results[1],split=label,stop=stop,
                scope="R < alpha on the entire indicated field tail only.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--delta",nargs=2,required=True)
    cli.add_argument("--cut",required=True)
    cli.add_argument("--split",default=".5")
    cli.add_argument("--stop",default="1")
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.output.resolve().parent,box(args.delta),args.cut,args.split,args.stop))
