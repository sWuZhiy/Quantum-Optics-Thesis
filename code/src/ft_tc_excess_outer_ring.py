"""Positive transfer kernel ring criterion on long temperature intervals."""
import argparse
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from ft_tc_excess_outer_extend import (CODE as BASE, OLD, box, transfer, ANCHOR, read_grid, budget as budget3, power, S, I,
    ONE, point, fmt, spectrum, tail, exp, demand, enclose, jet, weights, local_range,
    provenance, write, contiguous)
from ft_tc_crossing_moments import make
from ft_tc_crossing_fredholm import taylor_exp, SOURCES
from ft_tc_excess_outer_grid import roots
from ft_tc_strong_window_cover import compress, transform

CODE = tuple(dict.fromkeys((*BASE,*SOURCES,"excess_outer_ring")))
DEPTH, DEG, DEN = 365, 65, 4000
END = point(".35")
SPEC = OLD._replace(b0="6",rho="2.1",n=128)
N = 5


def table(label):
    """Raw Tr(-H)^m, with 2j transverse flips. Multiplication stays in integers."""
    raw,diag = make(N,DEG,0)
    c = DEN*F(label)/2
    demand(c.denominator==1,"energy scale")
    rows = [(j*(DEN//5)+s*int(c),*ls) for j,s,*ls in raw]
    v = [0]*(len(raw)+1)
    for i,_ in diag:
        v[i]=1
    lines = [[] for _ in range(DEG+1)]
    den = 1
    for m in range(DEPTH+1):
        if m:
            v = [d*v[i]+(DEN//2)*(v[a]+v[b]+v[c]+v[e]+v[f]+v[g]+v[h]+v[j])
                 for i,(d,a,b,c,e,f,g,h,j) in enumerate(rows)]
            v.append(0)
            den *= DEN
        for j in range(min(DEG,m//2)+1):
            a = S*sum(count*v[i+j] for i,count in diag)
            lines[j].append((a//den,-(-a//den)))
    demand(lines[0][0][0]==(1<<N)*S and lines[1][0][0]==N*(1<<(N-2))*S,"powers")
    return lines


def ring(lines,label,beta):
    d = point(label)
    v,w = (-beta*d).exp(),(-beta*(point(".8")+d)/2).exp()
    r = 2*w/(1-v+((1-v)*(1-v)+4*w*w).sqrt())
    lam = 1+r*w
    a = transfer(beta,d)[0]
    norm = power((-beta*(point(".2")+d/2)).exp()/lam,N)
    out = taylor_exp(N*beta*a,DEG)
    p = ONE
    b2 = beta*beta
    for j in range(1,DEG+1):
        p *= b2
        line = lines[j]
        x,y = line[-1]
        for k,(l,u) in enumerate(reversed(line[:-1])):
            den = (DEPTH-k)*S
            x = l+x*(beta.lo if x>=0 else beta.hi)//den
            y = u-(-y*(beta.hi if y>=0 else beta.lo)//den)
        out[j] -= (I(x,y)*p/factorial(2*j)+I(-1,1))*norm
    return out[1:]


def budget(label):
    """Analytic bound at |x|=.35 and in the beta ellipse."""
    real,imag,mod,k,B,gap,_ = spectrum(SPEC._replace(label=label))
    lo,d = I(real.lo),point(label)
    w,v = (-lo*(point(".8")+d)/2).exp(),(-lo*d).exp()
    m = point(".97")
    u = w/(m-v)
    z = k*((1+(w*w))/(point(".8")+d)+2*u*w*(1+v)/d+2*u*u*v*v/(point(".8")-d))
    z = z/(4*m*m*(1-u*u))
    major = exp(N*z*END)+(1<<N)*power(B,N)*exp(N*k*END.sqrt()/2)
    # Coefficient-wise Taylor bounds sum to this same majorant after weighting by END^j.
    alias = enclose(tail(SPEC.n,F(SPEC.rho),F(major.hi,S),0))
    demand(N<=6 and F(label)<=F(".4") and
           (1<<(N+1))*90**(DEPTH+1)*S<factorial(DEPTH+1),"Taylor budget")
    arg = N*enclose(F(50,3))*END.sqrt()/2
    j = 2*(DEG+1)
    ratio = arg*arg/((j+1)*(j+2))
    demand(ratio.hi<S,"Dyson")
    rem = (1<<N)*power(arg,j)/factorial(j)/(1-ratio)
    return I(alias.hi+rem.hi),dict(z=fmt(z.hi),major=fmt(major.hi),
                                  alias=fmt(alias.hi),real_tail=fmt(rem.hi))


def endpoint(label,domain,xmin,factor):
    err,bounds = budget(label)
    mid,r = SPEC.geometry()
    lines = table(label)
    vals = [ring(lines,label,mid+r*t) for t in roots(SPEC.n)]
    data = [jet(compress(list(c))) for c in zip(*transform(vals))]
    def visit(l,h,depth):
        b = mid+r*I(l,h)
        a,ex,ey = transfer(b,domain)
        z = transfer(b,point(label))[0]*b
        cent = weights((l+h)//2,(l+h)//2)
        half = I(h-(l+h)//2)
        co = [local_range(col,cent,half) for col in data]
        # Correct for the endpoint price in exp(N*z*x) by multiplying by 1-N*price*x.
        loss = factor*N*(ex/xmin+ey)
        penalty = taylor_exp(N*z,DEG-1)
        adjusted = [v-loss*w for v,w in zip(co,penalty)]
        # Retain only terms through j=DEG of exp, then subtract the j=DEG+1 term separately.
        adjusted.append(-loss*penalty[-1]*N*z/DEG)
        adjusted[0] -= err/xmin
        y = I(xmin.lo,END.hi)
        v = adjusted[-1]
        for c in reversed(adjusted[:-1]):
            v = c+y*v
        if v.lo>0 and a.lo>0 and loss.hi*END.hi<S*S:
            return [dict(s=I(l,h).pair(),beta=b.pair(),price=fmt(loss.hi),
                         gap=fmt(v.lo),alpha_min=fmt(a.lo))]
        demand(depth<9,"not separated "+label+" "+str(b.pair()))
        x=(l+h)//2
        return visit(l,x,depth+1)+visit(x,h,depth+1)
    rows = visit(-S,S,0)
    contiguous(rows,"s",-S,S)
    print(label,len(rows),flush=True)
    return dict(label=label,factor=factor.pair(),bounds=bounds,rows=rows)


def tail3(label,factor,domain,paths):
    spec = OLD._replace(label=label)
    data = read_grid(*paths,spec)
    b0,r = spec.geometry()
    err = budget3(spec)["errors"]
    mat = [jet(c) for c in data["ring"]]
    end = point(spec.end)
    def visit(l,h,depth):
        b = b0+r*I(l,h)
        a,ex,ey = transfer(b,domain)
        cent = weights((l+h)//2,(l+h)//2)
        half = I(h-(l+h)//2)
        co = [local_range(col,cent,half) for col in mat]
        z = transfer(b,point(label))[0]*b
        def cell(i,j,d):
            x = I(i,j)
            v = co[-1]
            for k in reversed(co[:-1]):
                v = k+x*v
            loss = factor*(ex+ey*x)
            left = v-point(err["field"])-3*loss*exp(3*z*x)
            if left.lo>0 and loss.hi<S:
                return [dict(x=x.pair(),gap=fmt(left.lo))]
            if d==10:
                return None
            m = (i+j)//2
            p = cell(i,m,d+1)
            q = cell(m,j,d+1) if p else None
            if q:
                return p+q
        if 16*a.lo*a.lo*end.lo>S**3 and a.lo>0:
            cells = cell(END.lo,end.lo,0)
            if cells:
                contiguous(cells,"x",END.lo,end.lo)
                return [dict(s=I(l,h).pair(),beta=b.pair(),alpha=fmt(a.lo),cells=cells)]
        demand(depth<12,"outer not separated "+str(b.pair()))
        m = (l+h)//2
        return visit(l,m,depth+1)+visit(m,h,depth+1)
    rows = visit(-S,S,0)
    contiguous(rows,"s",-S,S)
    return dict(label=label,error=err["field"],rows=rows)


def run(folder,domain,cut,split):
    t = point(split)
    xmin = point(cut)
    demand(0<t.lo<2*S and point(".39").lo<=domain.lo<domain.hi<=point(".398").hi
           and 0<xmin.lo<END.hi,"parameters")
    files = [[folder/ANCHOR[k]/name for name in ("grid.json","nodes.json.gz")]
             for k in domain.pair()]
    info = provenance(CODE,sum(files,[]))
    out = [endpoint(k,domain,xmin,v*v) for k,v in zip(domain.pair(),(t,2-t))]
    for k,v,paths,entry in zip(domain.pair(),(t,2-t),files,out):
        entry["outer"] = tail3(k,v*v,domain,paths)
    demand(provenance(CODE,sum(files,[]))["hashes"]==info["hashes"],"source drift")
    return dict(**info,passed=True,T=[".06","1/6"],n=N,depth=DEPTH,x_degree=DEG,
                delta=domain.pair(),x_min=cut,split=split,checks=out,
                scope="Strict R < alpha above field cutoff only.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--delta",nargs=2,required=True)
    cli.add_argument("--cut",required=True)
    cli.add_argument("--split",default=".7")
    args = cli.parse_args()
    demand(not args.output.exists(),"preserve earlier record")
    write(args.output,run(args.output.resolve().parent,box(args.delta),args.cut,args.split))
