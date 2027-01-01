"""Direct periodic traces at nonzero h, and a refined entropy enclosure."""
import argparse
from collections import Counter
from math import factorial
from pathlib import Path
import subprocess

from ft_tc_enclosure import I,S,fmt,ONE,ZERO
from ft_tc_open_trace import demand
from ft_tc_pair_trace import trace
from ft_tc_bridge_thermal import point,box,cost,response
from ft_tc_global_report import ROOT,sha,write
from ft_tc_upper_join import verified

ORDER=240


def power(y,n):
    z=ONE
    for _ in range(n):
        z=z*y
    return z


def periodic(n,t,d,h,order=ORDER):
    """Trace of exp(-H_n/T) for a periodic quantum ring with all sites active."""
    demand(2<=n<=7 and h.lo>=0 and t.lo>0,"ring domain")
    dim=1<<n
    def rotate(z,k):
        return ((z<<k)|(z>>(n-k)))&(dim-1)
    reps=Counter(min(rotate(z,k) for k in range(n)) for z in range(dim))
    neighbors=[[z^(1<<k) for k in range(n)] for z in range(dim)]
    # Flip sign by a unitary. Add a shift so every matrix element is positive or zero.
    shift=n*(point(".2")+d/2)/t
    diag=[]
    for z in range(dim):
        zz=n-2*(z^rotate(z,1)).bit_count()
        field=2*z.bit_count()-n
        diag.append(shift+(point(".2")*zz-d*field/2)/t)
    flip=h/(2*t)
    demand(min(a.lo for a in diag)>=0 and max(a.hi for a in diag)+n*flip.hi<=45*S,
           "positive series")
    demand(2*45<order+2 and 2*S*45**(order+1)<factorial(order+1),"matrix tail")
    def endpoint(upper):
        a=[q.hi if upper else q.lo for q in diag]
        f=flip.hi if upper else flip.lo
        total=0
        for i,count in reps.items():
            col=[0]*dim
            col[i]=S
            for k in range(order,0,-1):
                den=S*k
                adj=den-1 if upper else 0
                col=[(p*m+f*sum(col[y] for y in near)+adj)//den
                     for p,m,near in zip(a,col,neighbors,strict=True)]
                col[i]+=S
            total+=count*col[i]
        return total+dim if upper else total
    return I(endpoint(False),endpoint(True))*(-shift).exp()


def decision(z6,z7,tail):
    # z_n = sum_j y_j^n where y_j = lambda_j/(lambda_0 L).
    a=z6-1
    b=z7-1
    demand(0<tail.lo<=tail.hi<a.lo<=a.hi<S and b.lo>0, "power sums")
    # Compare exact integer powers, avoiding any loss of significance.
    if b.lo**6*S>a.hi**7:
        return "SR"
    if b.hi**6*S<(a.lo-tail.hi)**7:
        return "NP"
    raise ArithmeticError("unresolved trace comparison")


def field_point(t,d,g,x):
    beta=t.inv()
    h=x.sqrt()
    u,v=((-beta*(point("-.2")+s*d/2)).exp() for s in (-1,1))
    w=(-beta*point(".2")).exp()
    lam=(u+v+((u-v)*(u-v)+4*w*w).sqrt())/2
    level=lam*(beta*cost(g)*x).exp()
    z=[periodic(k,t,d,h)/power(level,k) for k in (6,7)]
    square=(trace(beta,d,h,h)-2*trace(beta,d,h,ZERO)+trace(beta,d,ZERO,ZERO))/(level*level)
    e=power(square,3)
    sign=decision(*z,e)
    return dict(T=fmt(t.lo),z6=z[0].pair(),z7=z[1].pair(),tail=e.pair(),witness=sign)


def refine(doc):
    sample=doc["example"]
    mono=doc["monotonic"]
    t=box(sample["T"])
    d=point(sample["delta"])
    x=box(sample["jump_x"])
    beta=t.inv()
    r=point(".22")
    ratio=x/(r*r)
    loss=point(mono["F_beta_abs"])*beta*beta*x+point(".6")*(1+beta/point(".6"))*ratio*ratio/(r*r-x)
    rt=response(t,d).d+I(-loss.hi,loss.hi)
    ds=x*rt
    q=t*ds
    def improvement(z,name):
        old=box(sample[name])
        demand(0<old.lo<z.lo<z.hi<old.hi,"refinement failed")
        return (old.hi-old.lo)//(z.hi-z.lo)
    return dict(R_T=rt.pair(),entropy_per_spin=ds.pair(),latent_heat_per_spin=q.pair(),
                factors=[improvement(ds,"entropy_per_spin"),improvement(q,"latent_heat_per_spin")])


def run(folder):
    path=folder/"jump.json"
    proof=verified(path)
    rec=proof["example"]
    d,g,x=[point(rec[k]) for k in ("delta","g","x_trial")]
    rows=[field_point(point(t),d,g,x) for t in rec["T"]]
    demand([z["witness"] for z in rows]==["NP","SR"],"disagreement at fixed x")
    paths=[path]+[Path(__file__).resolve().with_name("ft_tc_"+k+".py") for k in
           ("bridge_rings","pair_trace","enclosure","bridge_thermal","upper_join","global_report",
            "open_trace")]
    return dict(seed=None,base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,
                text=True).strip(),J="-0.2",omega="1",order=ORDER,passed=True,
                hashes={p.relative_to(ROOT).as_posix():sha(p) for p in paths},
                field=dict(x=fmt(x.lo),delta=fmt(d.lo),g=fmt(g.lo),rows=rows,
                           scope="NP/SR tags for D_g at one fixed x only: positive/negative."),
                refined=refine(proof))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    report=run(args.input.resolve())
    print(report["refined"])
    write(args.output,report)
