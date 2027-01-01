"""Two fixed temperatures, independent identically distributed optical samples.

The observations are finite integers. The conclusions use the accompanying
equilibrium moment and tail bounds and do not cover detector noise, cross-shot
correlations, or a search over candidate temperatures.
"""
from math import isqrt

from ft_tc_crossing_fredholm import S,I,ONE,ZERO,pt,mid,lower,upper,demand
from ft_tc_crossing_scaling import packed


def ratio(env,k):
    """Enclose normalized moment k of p=z^2 using the full density envelope."""
    demand(k in (1,2),"ratio order")
    a,b=ZERO,upper(env.high[k]/env.lo[0])
    left,right=a,b
    for high in (True,False):
        l,h=a,b
        for _ in range(20):
            c=mid((l+h)/2)
            edge=c.sqrt()
            if k==2:
                edge=edge.sqrt()
            parts=env.cap(edge)
            extra=parts[k]-c*parts[0]
            if high:
                value=env.high[k]-c*env.hi[0]-extra
                if value.hi<0:
                    h=c
                else:
                    l=c
            else:
                value=env.lo[k]-c*(env.lo[0]+env.err[0])+extra
                if value.lo>0:
                    l=c
                else:
                    h=c
        if high:
            right=h
        else:
            left=l
    return I(left.lo,right.hi)


def cut(env,cap):
    """Moments of p on p > cap, including an entire possibly cut bin."""
    left=isqrt(cap.lo*env.d*env.d//S)
    vals=[]
    for k in (1,2):
        j=2*k+1
        raw=sum(v*((i+1)**j-i**j) for i,v in enumerate(env.density[left:],left))
        vals.append(upper((I(raw)/(j*env.d**j)+env.err[k])/env.lo[0]))
    return vals


def variance(env,p1,p2,mu,delta):
    """Upper bound for Var(w^2 - 6 E[w] w), after clipping and flooring."""
    # For p >= cap >= 6*mu clipping cannot increase (p^2 - 6 mu p)^2.
    # In the remaining range integrate the derivative bound times delta.
    def bound(x):
        v=env.high[4]-12*x*env.hi[3]+36*x*x*env.high[2]
        return v/env.lo[0]
    base=I(max(bound(lower(mu)).hi,bound(upper(mu)).hi))
    drift=delta*(4*env.high[3]/env.lo[0]+36*mu*p2+72*mu*mu*p1)
    return upper(base+drift)


def ceil(v):
    return -(-v.hi//S)


def design(env,scale,p1,p2,gap,bits,step):
    """One trial detector: output min(floor(q^2/step), 2^bits-1)."""
    delta=scale*step
    cap=delta*((1<<bits)-1)
    if cap.lo<(6*p1).hi:
        return
    t1,t2=cut(env,cap)
    b1=delta+t1
    b2=2*delta*p1+t2
    bminus,bplus=upper(6*p1*b1),upper(b2)
    upper_mu=upper(p1)
    mu=I(max(0,(p1-b1).lo),upper_mu.hi)
    if (gap-bminus-bplus).lo<=0:
        return
    # Reserve strict slack after combining quantization and confidence width.
    radius=lower((gap-bminus-bplus)*499/1000)
    s=upper(p2-I(mu.lo)*I(mu.lo))
    v=variance(env,p1,p2,mu,delta)
    # U statistic over all pairs. Chebyshev per temperature, failure <= 1/40.
    # Var = V/n + 18 Var(w)^2/[n(n-1)].
    demand(s.lo>0 and v.lo>0,"variance upper bounds")
    def passes(n):
        return (40*(v/n+18*s*s/(n*(n-1)))).hi<=(radius*radius).lo
    l=1
    h=2
    while not passes(h):
        h*=2
    while l+1<h:
        n=(h+l)//2
        if passes(n):
            h=n
        else:
            l=n

    # Direct empirical moments, simultaneous Bernstein bounds on score and mean.
    span=upper(cap*cap+9*mu*mu)

    def plan(r):
        choices=[]
        for i in range(1,51):
            r1=lower(r*(100-i)/100)
            r2=I(((r-r1)/3).sqrt().lo-1)
            demand(r2.lo>0 and r1.lo*S+3*r2.lo**2<=r.lo*S,"moment budget")
            n1=ceil(pt("10.16")*(v+span*r1/3)/(r1*r1))
            n2=ceil(pt("10.16")*(s+cap*r2/3)/(r2*r2))
            choices.append((max(n1,n2),i,r1,r2))
        return min(choices)

    b,part,r1,r2=plan(radius)
    sign_only=lower((gap-I(max(bminus.hi,bplus.hi)))*999/1000)
    n0,part0,v1,v2=plan(sign_only)
    demand(pt("5.08").exp().lo>160*S and
           2*radius.hi+bminus.hi+bplus.hi<gap.lo and
           sign_only.hi+max(bminus.hi,bplus.hi)<gap.lo,
           "two-temperature confidence and sign")
    return dict(bits=bits,chebyshev=h,bernstein=b,split_percent=part,
                classification=n0,split_class=part0,
                **packed(step=step,delta=delta,cap=cap,T1=t1,T2=t2,
                         bias_minus=bminus,bias_plus=bplus,radius=radius,
                         mu=mu,V=v,variance_w=s,r1=r1,r2=r2,
                         sign_only=sign_only,class_r1=v1,class_r2=v2))


def samples(pair):
    """Choose the same detector and readout normalization at both temperatures."""
    stats=[(e,scale,ratio(e,1),ratio(e,2),gap) for e,scale,gap in pair]
    demand(len(stats)==2 and stats[0][1].pair()==stats[1][1].pair(),"matched scales")
    entries=[]
    for bits in (12,16):
        choices=[]
        for k in (8,12,16,20,24,28,32,40,48,56,64,80,96,112,128,160,192,224,256,320,384,512):
            trials=[design(*args,bits,ONE*k/(1<<bits)) for args in stats]
            if all(trials):
                choices.append(trials)
        if choices:
            a,b=min(choices,key=lambda rows:sum(r["bernstein"] for r in rows))
            entries.append(dict(bits=bits,cold=a,hot=b))
    return dict(moments=[packed(P1=a,P2=b) for _,_,a,b,_ in stats],detectors=entries)
