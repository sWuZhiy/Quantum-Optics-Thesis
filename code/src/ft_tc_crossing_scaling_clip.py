"""Distribution-free one-sided test of a negative physical Binder cumulant.

The detector saturates at a preselected q^2. The decision rule uses counts,
bit depth and requested kurtosis threshold only. All equilibrium information
is restricted to the separate alternative-power calculation.
"""
import argparse
from math import isqrt
from pathlib import Path

from ft_tc_crossing_fredholm import (
    S,I,ONE,ZERO,pt,upper,lower,mid,power,exp,demand)
from ft_tc_crossing_scaling import packed
from ft_tc_crossing_scaling_measure import DEST,JOBS,SCRIPTS,measure
from ft_tc_upper_join import box,verified
from ft_tc_scale_field import provenance
from ft_tc_global_report import write

LOG_NULL=pt("3")
LOG_ALT=pt("7.80")
COUNT=120
OUT=DEST/"saturation.json"


def span(a):
    return I(max(a.hi,S-a.lo))


def radius(V,s,n,L):
    """Minimum of two deterministic concentration thresholds, not two tests."""
    R=s*s
    return I(min((R*(L/(2*n)).sqrt()).hi,((2*V*L/n).sqrt()+2*R*L/(3*n)).hi))


def budget(i,bits):
    a,b=i*ONE/COUNT,(i+1)*ONE/COUNT
    s=I(max(b.hi,S-a.lo))
    loss=upper(2*s/((1<<bits)-1))
    return a,b,s,loss


def detect(n,sum_codes,sum_squares,bits=12,target="3"):
    """Reject E[q^4]/E[q^2]^2 <= target at one-sided 5 percent.

    K=floor((2**bits-1)*min(q**2/cap,1)) with a fixed predeclared cap.
    sum_codes=sum(K), sum_squares=sum(K*K). The input is uncentered.
    """
    d=pt(target)
    demand(all(type(z) is int for z in (n,sum_codes,sum_squares,bits))
           and 1<=bits<=32 and n>0 and d.lo>=3*S,"invalid readout")
    B=(1<<bits)-1
    demand(0<=sum_codes<=n*B and sum_codes**2<=n*sum_squares and
           sum_codes<=sum_squares<=sum_codes*B,"infeasible code moments")
    u=ONE*sum_codes/(n*B)
    v=ONE*sum_squares/(n*B*B)
    h=d*u
    vals=[]
    for i in range(COUNT):
        l,r,s,q=budget(i,bits)
        # The vertex of v-2*x*u+x^2/d is at x=d*u.
        z=I(max(l.lo,min(r.lo,h.lo)),max(l.hi,min(r.hi,h.hi)))
        cost=radius(s*s*(1-1/d)*r*r,s,n,LOG_NULL)
        vals.append((v-2*z*u+z*z/d-cost-q).lo)
    return dict(negative=min(vals)>0,**packed(target=d,margin=I(min(vals))))


def cap_moments(seq,env,C):
    """Integrals of min(1,z^2/C)^j against the even density on z>=0."""
    d=env.d
    edge=C.sqrt()
    k=min(len(seq),edge.lo*d//S)
    total=I(sum(seq))/d
    vals=[total]
    for j in range(1,5):
        r=2*j+1
        u=sum(y*((i+1)**r-i**r) for i,y in enumerate(seq[:k]))
        y=I(u)/(r*d**r*power(C,j))+I(sum(seq[k:]))/d
        if k<len(seq):
            # Use the true threshold for an incomplete grid cell.
            demand(edge.hi*d<=(k+1)*S,"ambiguous saturation bin")
            left=k*ONE/d
            y+=I(seq[k])*((power(edge,r)-power(left,r))/(r*power(C,j))-edge+left)
        vals.append(y)
    return vals


def score(env,tau2,cap,target):
    """Prove the true moments satisfy all the alternative inequalities."""
    C=tau2*cap
    d=target
    lo=cap_moments([a-b for a,b in zip(env.density,env.diff,strict=True)],env,C)
    hi=cap_moments(env.density,env,C)

    def prefix(u):
        if u.lo>=S:
            return [a-b for a,b in zip(hi[:3],lo[:3],strict=True)]
        demand(0<=u.lo<=u.hi<S,"clipping threshold")
        raw=env.cap((u*C).sqrt())
        return [z/power(C,j) for j,z in enumerate(raw)]

    out=[]
    root=(1-1/d).sqrt()
    for i in range(COUNT+1):
        x=ONE*i/COUNT
        def integrate(row):
            return row[2]-2*x*row[1]+x*x/d*row[0]
        left,right=prefix(x*(1-root)),prefix(x*(1+root))
        diff=[a-b for a,b in zip(right,left,strict=True)]
        raw=integrate(lo)+integrate(diff)-(1-1/d)*x*x*env.err[0]
        if raw.lo<=0:
            return
        level=lower(raw/env.high[0])
        # Integrate the nonnegative square on the upper envelope.
        c=mid((hi[2]-2*x*hi[1])/hi[0])
        square=hi[4]-4*x*hi[3]+(4*x*x-2*c)*hi[2]+4*x*c*hi[1]+c*c*hi[0]
        var=upper((square+power(1+I(c.mag()),2)*env.err[0])/env.lo[0])
        demand(var.lo>0,"nonzero variance bound")
        out.append((level,var,span(x)))
    return out


def size_for(rows,bits,d):
    if rows is None:
        return
    interpolation=upper(1/(4*d*COUNT*COUNT))
    cells=[]
    for i in range(COUNT):
        _,r,s,loss=budget(i,bits)
        price=interpolation+2*loss
        if min(rows[i][0].lo,rows[i+1][0].lo)<=price.hi:
            return
        cells.append((price,s,upper(s*s*(1-1/d)*r*r)))

    def check(n):
        power_levels=[w-radius(v,s,n,LOG_ALT) for w,v,s in rows]
        smallest=min((min(power_levels[i].lo,power_levels[i+1].lo)
                      -(price+radius(v,s,n,LOG_NULL)).hi)
                     for i,(price,s,v) in enumerate(cells))
        return smallest

    a,b=1,2
    while check(b)<=0:
        b*=2
        if b>10**14:
            return
    while a+1<b:
        c=(a+b)//2
        if check(c)>0:
            b=c
        else:
            a=c
    return dict(shots=b,bits=bits,**packed(margin=I(check(b)),
                min_score=I(min(w.lo for w,_,_ in rows)),interpolation=interpolation))


def plan(env,meta,caps,targets):
    cases=[]
    for cap in caps:
        for target in targets:
            d=pt(target)
            rows=score(env,power(box(meta["tau"]),2),ONE*cap,d)
            for bits in (12,16):
                val=size_for(rows,bits,d)
                if val:
                    cases.append(dict(cap=cap,target=target,**val))
    out=[]
    for target in targets:
        for bits in (12,16):
            opts=[q for q in cases if q["bits"]==bits and q["target"]==target]
            if opts:
                out.append(min(opts,key=lambda x:x["shots"]))
    return out


def run():
    demand(exp(LOG_NULL).lo>20*S and exp(LOG_ALT).lo>20*(COUNT+1)*S,"tail budgets")
    out=[]
    files=[]
    for name,index in (("rounded",1),("rounded",2),("crossing",2)):
        path=DEST/(name+".json")
        files.append(path)
        prior=verified(path)["rows"][index]
        n,t,d,slots,cap,_=JOBS[name][index]
        point=(".04482",".16",".427") if name=="rounded" else None
        env,meta=measure(n,t,d,slots,cap,point)
        demand(all(prior["cold"][k]==v for k,v in meta.items()),"power input")
        plans=plan(env,meta,(44,48,52,56,60,64,72),("3","3.15"))
        demand(any(z["target"]=="3" and z["bits"]==12 for z in plans),"negative sign")
        out.append(dict(kind=name,N=n,t=t,plans=plans))
        print(name,n,[(v["target"],v["bits"],v["cap"],v["shots"]) for v in plans],flush=True)
    return dict(**provenance((*SCRIPTS,"crossing_scaling_clip"),files),
        passed=True,cells=COUNT,rows=out,scope="A single fixed condition, target and "
        "detector. One-sided level 5% over nonzero uncentered second moments with "
        "finite fourth moments. Power at least 95% for the listed Gibbs alternative. "
        "No bound for a data-selected cap or simultaneous use of several plans.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,default=OUT)
    path=cli.parse_args().output
    if path.exists():
        raise FileExistsError(path)
    write(path,run())
