"""Uniform outward beta interpolation and small-field calculus at Delta=0.40024."""
import argparse
from fractions import Fraction as F
from pathlib import Path
import platform
import subprocess
from functools import lru_cache

from ft_tc_bridge_thermal import point,box,response
from ft_tc_enclosure import I,ONE,ZERO,S,scaled,fmt,Jet
from ft_tc_global_report import ROOT,sha,write
from ft_tc_open_trace import demand
from ft_tc_rectangle import derivative,roots
from ft_tc_scale_coeff import coefficients,DELTA
from ft_tc_upper_bounds import tail,enclose

N=128
B=point("8")
W=point(".37")
X=point(".00012")
R=point(".0484")
D=DELTA
T=box([".1196",".131"])
BRIDGE=ROOT/"results"/"runs"/"2027-01-01-ft-tc-bridge"


def provenance(names,files=()):
    paths=[Path(__file__).resolve().with_name("ft_tc_"+k+".py") for k in names]+list(files)
    return dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,
                text=True).strip(),seed=None,J="-0.2",omega="1",python=platform.python_version(),
                hashes={p.relative_to(ROOT).as_posix():sha(p) for p in paths})


def power(x,n):
    a=ONE
    for _ in range(n):
        a=a*x
    return a


def pm(x):
    return I(-x.hi,x.hi)


def weights(s):
    """Chebyshev recurrence with residual bound, avoiding naive interval wrapping."""
    demand(s.mag()<=S,"outside [-1,1]")
    m=(s.lo+s.hi)//2
    r=max(m-s.lo,s.hi-m)
    v=[S,m]
    for k in range(2,N):
        v.append(2*m*v[-1]//S-v[-2])
    return [I(max(-S,y-k*k*(r+1)),min(S,y+k*k*(r+1))) for k,y in enumerate(v)]


def dot(a,b):
    lo=hi=0
    for u,v in zip(a,b,strict=True):
        p=u.lo*v.lo,u.lo*v.hi,u.hi*v.lo,u.hi*v.hi
        lo+=min(p)
        hi+=max(p)
    return I(lo//S,-(-hi//S))


def setup():
    # The ellipse is in Re beta > 7, |beta| < 9. Reuse the old log contour.
    demand((B-5*W/3).lo>7*S and (B+5*W/3).hi<9*S and
           (T.inv()+point(".6")).hi<9*S and (T.inv()-point(".6")).lo>7*S,
           "analytic domain")
    demand((B-W).hi<T.inv().lo<=T.inv().hi<(B+W).lo,"real domain")
    demand(R.lo==scaled(".22")**2//S and N==128, "Cauchy parameters")
    limits=[]
    for k in range(1,6):
        major=F(3,5)/(7*F(".0484")**k)
        limits.append([enclose(tail(N,F(3),major,j)/F(".37")**j) for j in range(3)])
    return limits


def generate():
    src=provenance(("scale_field","scale_coeff","independent_rings","enclosure","global_report",
                    "rectangle","rectangle_nodes","upper_bounds","bridge_thermal","open_trace"),
                   [BRIDGE/"jump.json"])
    nodes=roots(N)
    samples=[]
    for node in nodes:
        b=B+W*node
        samples.append(coefficients(b))
    basis=list(zip(*(weights(s) for s in nodes)))
    def fit(values):
        return [(2 if i else 1)*dot(col,values)/N for i,col in enumerate(basis)]
    coeff=[fit(col) for col in zip(*samples)]
    doc=dict(**src,delta=fmt(D.lo),N=N,center=fmt(B.lo),half_width=fmt(W.lo),ellipse=3,
             h_radius=".22",log_max=".6",x_max=fmt(X.lo),
             budgets=[[fmt(a.hi) for a in row] for row in setup()],
             curves=[[q.pair() for q in row] for row in coeff])
    field=Field(doc)
    for t in (".1196",".12",".125",".13",".131"):
        a=point(t)
        for v,z in zip(coefficients(a.inv()),field.jets(a),strict=True):
            demand((v-z.v).sign()==0,"off-grid coefficient mismatch")
        ref=response(a,D)
        first=field.jets(a)[0]
        demand(all(not (getattr(ref,k)+getattr(first,k)).sign()
                   for k in ("v","d","dd")),"Kubo mismatch")
    doc["audit"]=field.audit()
    return doc


def rem(x,j):
    """Sum of derivatives of x^n/R^(n+1) from n=5 onward, at x.hi."""
    u=I(x.hi)
    demand(x.lo>=0 and x.hi<=X.hi and 0<=j<=2,"field domain")
    v=R-u
    base=power(R,5)
    if j==0:
        return power(u,5)/(base*v)
    if j==1:
        return (5*power(u,4)/v+power(u,5)/(v*v))/base
    return (20*power(u,3)/v+10*power(u,4)/(v*v)+2*power(u,5)/(v*v*v))/base


class Field:
    def __init__(self,doc):
        self.bounds=setup()
        demand(doc["delta"]==fmt(D.lo) and doc["N"]==N and doc["ellipse"]==3 and
               doc["budgets"]==[[fmt(z.hi) for z in v] for v in self.bounds], "budget")
        self.polys=[]
        for curve in doc["curves"]:
            row=[box(v) for v in curve]
            demand(len(row)==N,"shape")
            grad=derivative(row)
            self.polys.append((row,grad,derivative(grad)))
        demand(len(self.polys)==5,"orders")

    def jets(self,t):
        return self._jets(t.lo,t.hi)

    @lru_cache(maxsize=1024)
    def _jets(self,lo,hi):
        t=I(lo,hi)
        demand(T.lo<=lo<=hi<=T.hi,"temperature domain")
        beta=t.inv()
        w=weights((beta-B)/W)
        out=[]
        for p,err in zip(self.polys,self.bounds,strict=True):
            v,g,h=[dot(row,w)/power(W,i)+pm(err[i]) for i,row in enumerate(p)]
            out.append(Jet(v,-g*beta*beta,h*power(beta,4)+2*g*power(beta,3)))
        return out

    def audit(self):
        # R_xx<0 on the full competitive box, including both quartic zeros.
        knots=[T.lo+i*(T.hi-T.lo)//32 for i in range(33)]
        x=I(0,X.hi)
        tiles=[]
        for l,r in zip(knots,knots[1:]):
            s=self.at(I(l,r))
            y=s.rxx(x)
            z=s.rt(x)
            demand(y.hi<0 and z.lo>0 and s.rx(X).hi<0,"global box")
            tiles.append(dict(T=I(l,r).pair(),Rxx=y.pair(),Rt=z.pair(),Rx_end=s.rx(X).pair()))
        return tiles

    def at(self,t):
        return Section(t,self.jets(t))


class Section:
    def __init__(self,t,jets):
        self.t=t
        self.jets=jets
        self.alpha,self.f,self.v,self.w,self.z=[q.v for q in jets]
        self.alpha=-self.alpha
        self.bound=point(".6")*t

    def gain(self,x):
        return -x*(self.f+x*(self.v+x*(self.w+x*self.z)))+pm(self.bound*rem(x,0))

    def rx(self,x):
        return -self.f-x*(2*self.v+x*(3*self.w+4*x*self.z))+pm(self.bound*rem(x,1))

    def rxx(self,x):
        return -2*self.v-x*(6*self.w+12*x*self.z)+pm(self.bound*rem(x,2))

    def rt(self,x):
        a,f,v,w,z=[q.d for q in self.jets]
        return -a-x*(f+x*(v+x*(w+x*z)))+pm((point(".6")+self.t.inv())*rem(x,0))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    p=cli.parse_args().output
    if p.exists():
        raise FileExistsError(p)
    doc=generate()
    print(max(float(r["Rxx"][1]) for r in doc["audit"]),min(float(r["Rt"][0]) for r in doc["audit"]))
    write(p,doc)
