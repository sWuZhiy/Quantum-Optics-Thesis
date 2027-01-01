"""Four simultaneous homodyne currents, one sign test, no dark record.

Products with four distinct indices remove the unknown independent
transmission factors. Variance control uses only the second moment of the
per-arm electronic noise. Samples here are real values, not digitized.
"""
import argparse
from math import comb
from pathlib import Path

from ft_tc_crossing_fredholm import I,S,pt,lower,upper,ONE,ZERO,demand,fmt
from ft_tc_crossing_loss import CODE as PRIOR,ceil,given,power,upper_moments
from ft_tc_upper_join import verified
from ft_tc_scale_field import provenance
from ft_tc_global_report import write

CODE=(*PRIOR,"crossing_split")


def ambiguity():
    """The two sources give *identical* post-loss single-arm distributions."""
    p=pt(".335")
    # Conditional displacement has probability p of a symmetric unit jump.
    a=p-3*p*p
    # Alternative source: random squared amplitude .9 or 1.1.
    b=pt("1.01")*p-3*p*p
    demand(a.hi<0<b.lo and (pt(".5")*pt(".9")).pair()==pt(".45").pair()
           and (pt(".5")*pt("1.1")).pair()==pt(".55").pair(),"nonidentifiability example")
    return dict(p=p.pair(),A=a.pair(),B=b.pair())


def displacement(mu):
    """Thermal force mixture, with a standard Gaussian peeled off."""
    out=[ONE]
    for i in range(1,5):
        correction=upper_moments(out+[ZERO],ONE,ONE)[i]
        v=mu[i]-correction
        hi=mu[i]-upper_moments([lower(x) for x in out]+[ZERO],ONE,ONE)[i]
        lo=max(0,v.lo)
        if i>=2:lo=max(lo,power(lower(out[1]),i).lo)
        demand(hi.hi>=lo,"moment consistency")
        out.append(I(lo,hi.hi))
    return out


def tilted_moment(m,k,h,j=0):
    # E[M^(2j) (2 + h M^2)^k]. Conditional second moments of the k currents.
    return sum(comb(k,i)*2**(k-i)*power(h,i)*m[i+j] for i in range(k+1))


def plan(v1,v2,dist,gap):
    options=[]
    for r in range(1,101):
        a=lower(gap*(200-r)/200)
        d=I((dist*dist+(gap-a)/3).sqrt().lo-dist.hi-2)
        demand(d.lo>0 and (a+6*dist*d+3*d*d).hi<=gap.lo,"combined error")
        args=[]
        for v,b in ((v1,d),(v2,a)):
            u=lower(b/(v+b*b))
            h=lower(u*b-u*u*(v+b*b)/2)
            demand(h.lo>0,"tail")
            args.append((ceil(pt("5.49")/h),fmt(u.lo)))
        options.append((max(z[0] for z in args),r,a,d,args))
    n,r,a,d,w=min(options)
    return dict(shots=n,score_r=fmt(a.lo),pair_r=fmt(d.lo),
                pair_alpha=w[0][1],score_alpha=w[1][1])


def prove(u,mu,band):
    """Identical support bounds, distributions may differ across channels."""
    m=displacement(mu)
    l,h=lower(band)/4,upper(band)/4
    means=I((l*m[1]).lo,(h*m[1]).hi)
    c=I((means.lo+means.hi)//2)
    dist=I((means-c).mag())
    gap=lower(3*I(min(abs(u.lo),abs(u.hi)))*power(l*mu[1],2))
    # A = Y1 Y2, B = Y3 Y4, L = A B - 3 c (A + B).
    # Bound E[L^2] from the conditional first and second moments.
    e2=upper(tilted_moment(m,2,h))
    b=upper(tilted_moment(m,4,h))
    eab=upper(h*h*m[2])
    cross=lower(l*(m[1]+2*l*m[2]+l*l*m[3]))
    v1=upper(e2-power(lower(means),2))
    v2=upper(b+18*c*c*(e2+eab)-12*c*cross)
    demand(gap.lo>0 and min(v1.lo,v2.lo)>0,"positive moments")
    return dict(M=[x.pair() for x in m[1:]],means=means.pair(),c=fmt(c.lo),
                gap=fmt(gap.lo),V_pair=fmt(v1.hi),V_score=fmt(v2.hi),
                blind=plan(v1,v2,dist,lower(gap*499/1000)),
                classification=plan(v1,v2,dist,lower(gap*999/1000)))


def run(rounded,calib):
    q=verified(rounded)
    a=verified(calib)
    demand(q["passed"] and a["passed"] and q["task"]=="rounded"
           and pt("5.49").exp().lo>240*S,"two temperatures, three estimates, two tails")
    out=[]
    for row in q["rows"]:
        n=row["N"]
        data=[x for x in a["data"] if x["n"]==n]
        for dr in (ZERO,pt(".000001"),pt(".00001")):
            for lo,hi in ((".45",".55"),(".3",".7"),(".8","1")):
                band=I(pt(lo).lo,pt(hi).lo)
                result={}
                for j,k in enumerate(("cold","hot")):
                    u,mu=given(row[k],row["sampling"]["moments"][j],data[j],dr)
                    result[k]=prove(u,mu,band)
                shots=sum(b["blind"]["shots"] for b in result.values())
                out.append(dict(N=n,radius=fmt(dr.hi),eta=band.pair(),combined=shots,**result))
                print(n,fmt(dr.hi),lo,shots)
    return dict(**provenance(CODE,[rounded,calib]),passed=True,ambiguity=ambiguity(),
                model="4 equal outputs, independent channel variables, fixed phase and zero, "
                      "additive independent electronic variance <= 1, no clipping",
                rows=out,risk="<=0.05 jointly for specified temperature pair")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("rounded","calib","output"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    if a.output.exists():raise FileExistsError(a.output)
    write(a.output,run(a.rounded.resolve(),a.calib.resolve()))
