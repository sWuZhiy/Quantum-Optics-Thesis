"""Outward expansions of the exact fixed-coupling Schur determinant.

J=-1/5, Delta=.04, omega=k_B=1. K counts powers of x=h^2. All
comparison decisions use integer endpoints. See finite-t-crossing-roots.md.
"""
import gzip
import json
from fractions import Fraction as Fr
from math import factorial
from pathlib import Path

from ft_tc_crossing_roots_trace import ENDS,STEPS,K,BASE
from ft_tc_enclosure import I,ONE,ZERO,S,scaled,fmt
from ft_tc_global import P,sym,times
from ft_tc_global_report import ROOT,sha
from ft_tc_rectangle import transform,derivative,roots
from ft_tc_scale_field import dot,power
from ft_tc_scaleup_field_fold import pt,demand,mid
from ft_tc_scaleup_field_witness_nodes import MID,HALF,G,D,CODE
from ft_tc_upper_bounds import cos_lower,enclose

N=32
ORDER=8
R=16
K0=1/(16*G*G)
INPUT=ROOT/"results"/"runs"/"2027-01-02-ft-tc-crossing"/"roots"/"worker"
SOURCES=(*CODE,"rectangle","upper_bounds","crossing_roots_trace","crossing_roots_schur")


def raw_files(folder=INPUT):
    return [folder/f"{e}-{suffix}"/f"{n}-{e}.json.gz"
            for n in range(1,ORDER+1) for suffix in ("1-7" if n<8 else "8-8",)
            for e in range(3)]


def read(folder=INPUT):
    source=Path(__file__).with_name("ft_tc_crossing_roots_trace.py")
    hashes={"code/src/"+source.name:sha(source)}
    result={}
    for i,p in enumerate(raw_files(folder)):
        n,e=1+i//3,i%3
        vals=json.loads(gzip.decompress(p.read_bytes()))
        demand((vals["base"],vals["n"],tuple(vals["ends"]),vals["seed"],vals["delta"],
                vals["J"],vals["order"],vals["depth"],vals["hashes"],vals["scale_digits"])==
               (BASE,n,ENDS[e],None,".04","-0.2",K,STEPS,hashes,60),"integer trace mismatch")
        mat=vals["values"]
        demand(len(mat)==STEPS+1 and all(len(row)==K+1 for row in mat),"matrix shape")
        result[n,e]=[[I(*z) for z in row] for row in mat]
    return result


def check_tail(beta):
    # Matrix with |h|=1 and all entries replaced by moduli has row sum <=6.
    # Bound the omitted terms after p=200 by 2 * 2^8 * 30^201 / 201!.
    demand(0<beta.lo and beta.hi<5*S and STEPS==200 and
           (1<<9)*S*30**201<factorial(201),"open trace tail")


def horner(beta,row):
    value=row[-1]
    for j in range(STEPS,0,-1):
        value=value*beta/j+row[j-1]
    return value


def poly(v):
    # Extra coefficient receives all higher powers and is never used.
    demand(len(v)==K+1,"power count")
    return P([*v,ZERO])


def moments(beta,raw):
    j=pt("-.2")
    u,v=[(-beta*(j+s*D/2)).exp() for s in (-1,1)]
    w=(beta*j).exp()
    inv=2/(u+v+((u-v)*(u-v)+4*w*w).sqrt())
    a0=sym(*[poly([entry*inv]+[ZERO]*K) for entry in (u,w,v)])
    gs,ms=[a0],[a0]
    factor=inv
    check_tail(beta)
    for n in range(1,1+ORDER):
        factor=factor*inv
        g=sym(*[poly([(horner(beta,row)+I(-1,1))*factor for row in zip(*raw[n,e])])
                for e in range(3)])
        products=[times(ms[i],gs[n-i-1]) for i in range(n)]
        m=[[(g[i][k]-sum(e[i][k] for e in products)).exact_zeros(n)
            for k in range(2)] for i in range(2)]
        ms.append(m)
        gs.append(g)
    return ms


def weighted(ms,beta,cost=K0):
    rows=[]
    for j,m in enumerate(ms):
        z=-beta*(j+1)*cost
        v=[ONE]
        for k in range(1,K+1):
            v.append(v[-1]*z/k)
        q=poly(v)
        rows.append([q*m[0][0],q*m[0][1],q*m[1][1]])
    return rows


def matrix(rows):
    def build(u,diag):
        a=diag-sum(u)
        b=-sum(x*(j+1) for j,x in enumerate(u))
        return [P(v.t[:K+1]+[ZERO]*(K+1)) for v in (a,b)]
    (a,da),(b,db),(c,dc)=[build(u,int(i!=1)) for i,u in enumerate(zip(*rows))]
    # F = det / x. H = d_eta det, without dividing by x.
    f=(a*c-b*b).exact_zeros(1).t[1:-1]
    h=(a*dc+da*c-2*b*db).t[:-1]
    demand(len(f)==2*K and len(h)==2*K+1,"determinant degree")
    return f+h


def dyn(beta,x):
    a=beta*x.sqrt()/2
    return a.exp()+(-a).exp()-2


def alias():
    r=HALF*enclose((Fr(R)+Fr(1,R))/2)
    b,c=MID-r,MID+r
    p=r*D/((b*D).exp()-1)
    q=r*(D+pt(".8"))
    demand(b.lo>0 and cos_lower(2*p).lo>0 and cos_lower(q).lo>0 and
           p.hi<scaled(".7") and q.hi<scaled("1.4"),"complex normalization")
    x=pt(".026")
    l=(K0*c*x).exp()
    z=2*dyn(c,x)*l
    a=1+2*l/(1-z)
    h=2*l/((1-z)*(1-z))
    major=max((2*a*a/x).hi,(4*a*h).hi)
    demand(z.hi<S and major<10**5*S,"determinant majorant")
    e0=enclose(Fr(4*10**5,R**N)/(1-Fr(1,R)))
    e1=enclose(Fr(4*10**5*N*N,R**N)/(1-Fr(N+1,N)**2/R))/HALF
    demand(e1.hi<scaled("1e-25"),"derivative alias")
    return dict(max_x=x,majorant=I(major),value=e0,beta=e1)


def positive_bounds(x,beta,k=K0):
    # Entrywise positive upper series at x, for real beta.
    b=dyn(beta,x)
    l=(k*beta*x).exp()
    z=b*l
    demand(z.hi<S,"large-field moment bound")
    return l/(1-z),l/((1-z)*(1-z)),z


def m8(mid_ms,x,b0,b1):
    # Real path weights at b in [b0,b1] compared with the midpoint.
    d=I(max(b1.hi-MID.lo,MID.hi-b0.lo))
    ratio=b1/MID
    y=x*ratio*ratio
    far=pt(".7")
    tail=power(y/far,K+1)*power(dyn(MID,far),ORDER)
    demand(y.hi<far.lo,"moment radius")
    diag=sum(P(mid_ms[ORDER][i][i].t[:-1]).interval(y) for i in (0,1))
    return (diag+2*tail)*(pt(".44")*d*(ORDER+1)).exp()


def truncation(mid_ms,x,cost=K0):
    """Absolute coefficient majorants for entrywise, eta-weighted residuals."""
    b0,b1=MID-HALF,MID+HALF
    tr=m8(mid_ms,x,b0,b1)
    a,n,z=positive_bounds(x,b1,cost)
    u=tr*(cost*b1*x*(ORDER+1)).exp()
    later=u*z/(1-z)
    later_n=later*(ORDER+1+1/(1-z))
    far=pt(".7")
    demand(x.hi<far.lo,"tail radius")
    tail=power(x/far,K+1)
    q=dyn(b1,far)
    l=(cost*b1*far).exp()
    a_finite=sum(l*power(q*l,i) for i in range(ORDER+1))
    residue=later+tail*a_finite
    number=later_n+tail*a_finite*(ORDER+1)
    value=4*(1+a)*residue
    eta=4*((1+a)*number+n*residue)
    return dict(tr=tr,U=dyn(b1,x),w=z,entry=residue,number=number,det=value,eta=eta)


def errors(mid_ms,xmax,radius):
    budget=alias()
    z=truncation(mid_ms,radius)
    r=radius-xmax
    demand(r.lo>0 and budget["max_x"].lo>=radius.hi,"Cauchy radius")
    val=z["det"]/radius+budget["value"]
    db=(pt(".44")*z["eta"]+2*z["det"]/(MID-HALF)/r)/radius+budget["beta"]
    # Sum p*(x/X)^p <= x/(X-x) times the coefficient mass at X.
    eta=z["eta"]+budget["value"]
    errs=[val,val/r,2*val/(r*r),db,eta]
    return [I(-e.hi,e.hi) for e in errs],dict(xmax=xmax,radius=radius,**z,**{
           "err_"+name:e for name,e in zip(("F","Fx","Fxx","Fb","H"),errs)})


def power_eval(terms,x):
    ans=ZERO
    for v in terms[::-1]:
        ans=ans*x+v
    return ans


def diff(v):
    return [i*z for i,z in enumerate(v) if i]


def cheb(s):
    demand(s.mag()<=S+10**4,"outside Chebyshev panel")
    y=mid(s)
    r=(s-y).mag()
    p=[ONE,y]
    for _ in range(2,N):
        p.append(2*y*p[-1]-p[-2])
    return [I(max(-S,v.lo-k*k*r),min(S,v.hi+k*k*r)) for k,v in enumerate(p)]


class Schur:
    def __init__(self,raw,data=None):
        self.mid=moments(MID,raw)
        self.alias=alias()
        panels=[]
        terms=[]
        if data is None:
            data=generate(raw)
        for flat in data:
            demand(len(flat)==3*(1+ORDER)*(K+1),"incomplete interpolation")
            terms.append(flat)
            line=[poly(flat[i:i+K+1]) for i in range(0,len(flat),K+1)]
            panels.append(matrix([line[i:i+3] for i in range(0,len(line),3)]))
        demand(len(terms)==N,"missing panels")
        self.terms=list(zip(*transform(terms)))
        self.cols=list(zip(*transform(panels)))
        self.db=[derivative(v) for v in self.cols[:2*K]]

    def panel(self,beta):
        w=cheb((beta-MID)/HALF)
        row=[dot(w,col) for col in self.cols]
        fb=[dot(w,col)/HALF for col in self.db]
        f=row[:2*K]
        return [f,diff(f),diff(diff(f)),fb,row[2*K:]]

    def evaluator(self,r,rad):
        err,meta=errors(self.mid,r,rad)
        def bounds(b,x):
            demand(0<=x.lo<=x.hi<=r.hi,"field range")
            return [power_eval(v,x)+e for v,e in zip(self.panel(b),err)]
        return bounds,meta

def generate(raw):
    for node in roots(N):
        b=MID+HALF*node
        rows=weighted(moments(b,raw),b)
        yield [z for line in rows for v in line for z in v.t[:K+1]]


def save(path):
    from ft_tc_scale_field import provenance
    demand(not path.exists(),"output exists")
    raw=read()
    rows=[[[v.lo,v.hi] for v in vec] for vec in generate(raw)]
    obj=dict(**provenance(SOURCES,raw_files()),delta=D.pair(),g=G.pair(),
             panel=[MID.pair(),HALF.pair()],N=N,K=K,order=ORDER,rows=rows)
    path.write_bytes(gzip.compress(json.dumps(obj,separators=(",",":")).encode(),mtime=0))


def load(path):
    obj=json.loads(gzip.decompress(path.read_bytes()))
    demand((obj["delta"],obj["g"],obj["panel"],obj["N"],obj["K"],obj["order"])==
           (D.pair(),G.pair(),[MID.pair(),HALF.pair()],N,K,ORDER),"node metadata")
    files=[ROOT/"code"/"src"/f"ft_tc_{name}.py" for name in SOURCES]+raw_files()
    demand(obj["hashes"]=={p.relative_to(ROOT).as_posix():sha(p) for p in files},
           "source drift")
    return Schur(read(),[[I(*z) for z in vec] for vec in obj["rows"]])


if __name__=="__main__":
    import argparse
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    save(cli.parse_args().output)
