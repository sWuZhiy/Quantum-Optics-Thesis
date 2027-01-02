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

CODE = tuple(dict.fromkeys((*BASE,*SOURCES,"excess_outer_ring","descent_far")))
DEPTH, DEG, DEN = 365, 98, 4000
END = point("1.6")
SPEC = OLD._replace(b0="9/2",b1="12",rho="2",n=128)
N = 5



from functools import lru_cache
from ft_tc_strong_window_bounds import ellipse

LABELS = ("0.38","0.3825","0.385","0.39")
# Add the piecewise linear support beta*m to beta*alpha (m in millionths).
LEVELS = (("4.5","5.75",(0,0,0,0)),("5.75","6",(4,0,0,0)),
          ("6","6.5",(11,2,0,0)),("6.5","12",(16,6,0,0)))
START = point(".085")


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
    """Analytic bound at |x|=1.6 and in the beta ellipse."""
    real,imag,k = ellipse(SPEC)
    lo,d = I(real.lo),point(label)
    w,v = (-lo*(point(".8")+d)/2).exp(),(-lo*d).exp()
    m = point(".97")
    demand((point(".03")*(m-v)-w*w).lo>0,"zero isolation")
    B = 1/m
    u = w/(m-v)
    z = k*((1+(w*w))/(point(".8")+d)+2*u*w*(1+v)/d+2*u*u*v*v/(point(".8")-d))
    z = z/(4*m*m*(1-u*u))
    major = exp(N*z*END)+(1<<N)*power(B,N)*exp(N*k*END.sqrt()/2)
    # Coefficient-wise Taylor bounds sum to this same majorant after weighting by END^j.
    alias = enclose(tail(SPEC.n,F(SPEC.rho),F(major.hi,S),0))
    demand(N<=6 and F(label)<=F(".4") and
           (1<<(N+1))*90**(DEPTH+1)*S<factorial(DEPTH+1),"Taylor budget")
    arg = N*enclose(F(12))*END.sqrt()/2
    j = 2*(DEG+1)
    ratio = arg*arg/((j+1)*(j+2))
    demand(ratio.hi<S,"Dyson")
    rem = (1<<N)*power(arg,j)/factorial(j)/(1-ratio)
    return I(alias.hi+rem.hi),dict(z=fmt(z.hi),major=fmt(major.hi),
                                  alias=fmt(alias.hi),real_tail=fmt(rem.hi))



@lru_cache(4)
def base(label):
    mid,r = SPEC.geometry()
    lines = table(label)
    vals = [ring(lines,label,mid+r*t) for t in roots(SPEC.n)]
    return [jet(compress(list(c))) for c in zip(*transform(vals))]


def endpoint(ix,domain):
    label=LABELS[ix]
    err,bounds=budget(label)
    mid,r=SPEC.geometry()
    data=base(label)
    def visit(l,h,depth):
        b = mid+r*I(l,h)
        a,ex,ey = transfer(b,domain)
        z = transfer(b,point(label))[0]*b
        cent = weights((l+h)//2,(l+h)//2)
        half = I(h-(l+h)//2)
        co = [local_range(col,cent,half) for col in data]
        lift = min(row[ix] for lo,hi,row in LEVELS if point(lo).lo<=b.hi and b.lo<=point(hi).hi)
        adjust = N*(b*lift/10**6-ex/START-ey)
        penalty = taylor_exp(N*z,DEG)
        adjusted = [v+adjust*w for v,w in zip(co+[point("0")],penalty)]
        adjusted[0] -= err/START
        def verify(l,r):
            v=adjusted[-1].lo
            for c in reversed(adjusted[:-1]):
                v=c.lo+v*(l if v>=0 else r)//S
            if v>0 or (r-l)*4096<=S:
                return v
            h=(l+r)//2
            u=verify(l,h)
            return u if u<=0 else min(u,verify(h,r))
        check=verify(START.lo,END.hi)
        if check>0 and (adjust*END).lo>-S and 16*a.lo*a.lo*END.lo>S**3 and a.lo>0:
            return [dict(s=I(l,h).pair(),beta=b.pair(),lift=lift,correction=adjust.pair(),
                         gap=fmt(check),alpha_min=fmt(a.lo))]
        demand(depth<13,"not separated "+str((label,b.pair(),fmt(check))))
        m=(l+h)//2
        return visit(l,m,depth+1)+visit(m,h,depth+1)
    rows=visit(-S,S,0)
    contiguous(rows,"s",-S,S)
    print(label,len(rows),flush=True)
    return dict(label=label,bounds=bounds,rows=rows)


def run():
    info=provenance(CODE)
    domains=[box(LABELS[i:i+2]) for i in range(3)]
    out=[dict(delta=d.pair(),faces=[endpoint(j,d) for j in (i,i+1)]) for i,d in enumerate(domains)]
    contiguous(out,"delta",point(".38").lo,point(".39").hi)
    demand(info==provenance(CODE),"source drift")
    return dict(**info,passed=True,panels=out,levels=LEVELS,anchors=LABELS,
                beta=["4.5","12"],x_min=fmt(START.lo),n=N,degree=DEG,depth=DEPTH,
                scope="Upper envelope only. Requires the near-field support check.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
