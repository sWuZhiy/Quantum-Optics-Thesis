"""Simultaneous equilibrium quadrature Binder bounds on finite integer rings.

The short-ring spectral filter controls the static measure. Independent
one-sided Gaussian convolutions give density bounds for a *single-time*
physical quadrature. All comparisons use outward integer arithmetic.
"""
import argparse
from functools import lru_cache
from math import comb
from pathlib import Path

from ft_tc_crossing_scaling_activity import (
    Static,TRACES,LIMIT,poly,ring_bound,rat,ring_moment,power_root,convex_sites)
from ft_tc_crossing_scaling import packed,FOLD,CHART,FOLDER
from ft_tc_crossing_scaling_region import Domain,CODES
from ft_tc_crossing_roots_gauge import gauge,PI
from ft_tc_crossing_roots_response import pair_floor
from ft_tc_crossing_scaling_response import modes,third,response
from ft_tc_crossing_fredholm import (
    S,I,ONE,ZERO,SOURCES,scaled,power,pt,pm,mid,exp,demand,inputs,upper,lower,zero,Fredholm)
from ft_tc_global_report import write
from ft_tc_scale_field import provenance
from ft_tc_crossing_scaling_samples import samples

GRID=16
DEG=19
FAR=10
TAIL=pt("1e-14")


@lru_cache(maxsize=1)
def normal_table():
    """Taylor antiderivative of exp(-y^2/2)/sqrt(2 pi) on the positive axis."""
    rows=[]
    step=ONE/GRID
    # On any unit disk centered on the real axis |phi|<1.
    err=pm(2*power(step,DEG+1))
    value=ZERO
    for k in range(FAR*GRID):
        center=k*step
        density=exp(-center*center/2)/(2*PI).sqrt()
        f=[ZERO,density]
        row=[value]
        for i in range(DEG):
            row.append(f[-1]/(i+1))
            f.append(-(center*f[-1]+f[-2])/(i+1))
        row[0]+=err
        rows.append(row)
        value=poly(row,step)
    demand((ONE/2-value).mag()<scaled("1e-20"),"normal integral")
    return rows


def cdf(z):
    """Normal integral from zero to z >= 0."""
    demand(z.lo>=0,"negative normal offset")
    i=z.lo*GRID//S
    if i>=FAR*GRID:
        return I(S//2-scaled("1e-20"),S//2)
    v=poly(normal_table()[i],I(z.lo-i*S//GRID))
    return I(max(0,v.lo),min(S//2,v.hi+z.hi-z.lo))


def kernel(d,sigma,H):
    """Mass of a centered Gaussian on each positive bin of width 1/d."""
    u=1/(d*sigma)
    prior=ZERO
    vals=[]
    for i in range(1,H+1):
        nxt=cdf(u*i)
        r=nxt-prior
        vals.append(I(max(0,r.lo),r.hi))
        prior=nxt
    return vals


def widths(rec,b,scale,slots):
    """Bounds on sigma(v) at equally spaced imaginary-time points."""
    lam2=rec["lambda2"]
    rad=(1+lam2).sqrt()
    def cosh(x):
        return (x.exp()+(-x).exp())/2
    z=b*rad/2
    sinh=(z.exp()-(-z).exp())/2
    offset=rec["origin"]
    def at(v):
        raw=v*(b-v)/b-(cosh(z)-cosh(z-v*rad))/(rad*sinh)
        return (scale*(offset+lam2*raw/(1+lam2))).sqrt()
    vals=[at(b*i/(2*slots)) for i in range(slots+1)]
    demand(not (power(vals[-1],2)-scale*rec["variance"]).sign()
           and all(y.lo>x.hi>0 for x,y in zip(vals,vals[1:])),"variance ordering")
    return vals


def masses(rec,b,scale,d,slots):
    """Positive-axis kernel for each side of the measure comparison."""
    sigmas=widths(rec,b,scale,slots)
    lower_sd=(scale*rec["base"]).sqrt()
    top=max(lower_sd.hi,sigmas[-1].hi)
    H=-(-FAR*d*top//S)
    demand(H>0 and top<S and slots>0,"noise range")
    anchor=kernel(d,lower_sd,H)
    hi=[0]*H
    # sigma(v) increases, hence the density is bounded above by
    # sigma_R/sigma_L times the normal density at sigma_R.
    for l,r in zip(sigmas,sigmas[1:]):
        k=kernel(d,r,H)
        mass=(r/l*rec["factor"]/slots).hi
        for i,p in enumerate(k):
            hi[i]+=-(-mass*p.hi//S)
    return [p.lo for p in anchor],hi,sigmas,lower_sd


def convolution(left,right):
    """Exact nonnegative integer convolution by carry-free packing."""
    demand(min(left)>=0 and min(right)>=0,"negative coefficient")
    size=min(len(left),len(right))
    width=((size*max(left)*max(right)).bit_length()+7)//8
    demand(width>0,"zero measure")
    def packed(vector):
        return int.from_bytes(b"".join(k.to_bytes(width,"little") for k in vector),"little")
    data=(packed(left)*packed(right)).to_bytes((len(left)+len(right)-1)*width,"little")
    return [int.from_bytes(data[k:k+width],"little") for k in range(0,len(data),width)]


def envelope(source,shift,high):
    """Even, piecewise constant density, then a positive-mass convolution."""
    f=([v.hi for v in source] if high else [v.lo for v in source])
    a=[0]+f[::-1]+f+[0]
    b=[(max if high else min)(i,j) for i,j in zip(a,a[1:])]
    c=convolution(b,shift[::-1]+shift)
    c=c[len(source)+len(shift):]
    return [-(-v//S) if high else v//S for v in c]


def source(static,n,xscale,d):
    M=(LIMIT/xscale).sqrt().lo*d//S
    edge=ONE*M/d
    demand((16*static.m*static.m*xscale*edge*edge).lo>S,"norm tail")
    tiles=convex_sites(static,n,xscale,d,M)
    # For y>=edge the oscillator penalty increases at least quadratically.
    alpha=static.beta*static.m*xscale*n
    a=PI.sqrt()/(2*alpha.sqrt())
    integral=[a,1/(2*alpha)]
    for j in range(2,9):
        integral.append((j-1)*integral[-2]/(2*alpha))
    edge_weight=upper(static.ring(xscale*edge*edge,n)[0])
    tail=[edge_weight*sum(comb(2*j,i)*power(edge,2*j-i)*integral[i]
                         for i in range(2*j+1)) for j in range(5)]
    return tiles,tail


def moments(seq,d):
    out=[]
    for j in (1,3,5,7,9):
        u=sum(a*((i+1)**j-i**j) for i,a in enumerate(seq))
        out.append(I(u)/(j*d**j))
    return out


def shifted(a,b):
    """Positive-half moments of source, full moments of even shift."""
    return [sum(comb(2*k,2*j)*a[j]*b[k-j] for j in range(k+1)) for k in range(5)]


def noise_error(seq,tail,beta,scale,rec,d):
    """Omitted high-field and Gaussian tails, and uncontrolled bridge events."""
    M=moments([k.hi for k in seq],d)
    all_moments=[v+w for v,w in zip(M,tail,strict=True)]
    variance=rec["variance"]*scale
    mass=rec["factor"]
    source_tail=shifted(tail,[mass*v*power(variance,j)
                              for j,v in enumerate((1,1,3,15,105))])
    gaussian_tail=shifted(M,[TAIL*mass]*5)
    # On the bad event the untransformed Holder shift is a free
    # Brownian increment. Keep its correlation with the event via C-S.
    p=upper(rec["bad"])
    var=scale*beta/4
    missed=shifted(all_moments,[p,*[(v*p).sqrt()*power(var,j)
                                     for j,v in enumerate((3,105,10395,2027025),1)]])
    return [upper(x+y+u*rec["free"]) for x,y,u in zip(
            source_tail,gaussian_tail,missed,strict=True)]


class Envelope:
    def __init__(self,lo,hi,err,d):
        self.d=d
        self.err=err
        self.lo=moments(lo,d)
        self.hi=moments(hi,d)
        self.density=hi
        self.high=[upper(v+r) for v,r in zip(self.hi,err,strict=True)]
        demand(self.lo[0].lo>0,"nonzero normalization")
        self.avg2=I((self.lo[1]/self.high[0]).lo,(self.high[1]/self.lo[0]).hi)
        diff=[h-l for l,h in zip(lo,hi,strict=True)]
        demand(min(diff)>=0,"negative envelope gap")
        self.diff=diff
        self.raw=[]
        for j in (1,3,5):
            row=[0]
            for i,v in enumerate(diff):
                row.append(row[-1]+v*((i+1)**j-i**j))
            self.raw.append(row)

    def prefix(self,y):
        """Three exact integrals of upper - lower up to the requested edge."""
        k=min(y*self.d//S,len(self.diff))
        a=[]
        for n,j in enumerate((1,3,5)):
            w=I(self.raw[n][k])/(j*self.d**j)
            if k<len(self.diff):
                w+=I(self.diff[k])*(power(I(y),j)-power(ONE*k/self.d,j))/j
            a.append(w)
        return a

    def cap(self,y):
        l,h=self.prefix(y.lo),self.prefix(y.hi)
        return [I(u.lo,v.hi) for u,v in zip(l,h,strict=True)]

    def test(self,d,a,high):
        # Q_a(y)=y^4-2d a y^2+d a^2, negative only between its two roots.
        root=(d*(d-1)).sqrt()
        lo,hi=self.cap(((d-root)*a).sqrt()),self.cap(((d+root)*a).sqrt())
        def integrate(row):
            m0,m1,m2=row[:3]
            return m2-2*d*a*m1+d*a*a*m0
        extra=integrate([v-u for u,v in zip(lo,hi,strict=True)])
        if high:
            return integrate(self.hi)-extra+self.err[2]+d*a*a*self.err[0]
        return integrate(self.lo)+extra-2*d*a*self.err[1]

    def above(self,d,target=ZERO):
        """Prove E[z^4]-d E[z^2]^2 > target by interpolating quadratics."""
        def at(a):
            return self.test(d,a,False)-target*self.high[0]

        def rec(a,b,fl,fr,depth):
            price=d*(b-a)*(b-a)*self.high[0]/4
            m=min(fl.lo,fr.lo)-price.hi
            if m>0:
                return 1,m
            if min(fl.lo,fr.lo)<=0 or depth>=16:
                return 0,0
            c=mid((a+b)/2)
            v=at(c)
            count,margin=rec(a,c,fl,v,depth+1)
            if not count:
                return 0,0
            k,bound=rec(c,b,v,fr,depth+1)
            if not k:
                return 0,0
            return count+k,min(margin,bound)

        l,h=lower(self.avg2),upper(self.avg2)
        return rec(l,h,at(l),at(h),0)

    def below(self,d):
        """One witness suffices for M4 M0 < d M2^2."""
        a,b=ZERO,upper(2*self.avg2)
        for i in range(32):
            c,e=mid((2*a+b)/3),mid((a+2*b)/3)
            if self.test(d,c,True).hi<self.test(d,e,True).hi:
                b=e
            else:
                a=c
        y=mid((a+b)/2)
        return y,self.test(d,y,True)


class Response:
    """Secant at (0.70 J, 0.85 Delta) using the six-site static trace."""
    def __init__(self,st,N):
        self.beta=st.beta
        self.price=st.price
        self.ref=zero(st.beta,st.d)[0]
        ratio=pt(".70")
        delta=st.d*(1+ratio)/(2*ratio)
        temp=st.T/ratio
        z=Fredholm(TRACES,rat(delta),rat(temp),jets=0,count=6,domain=(temp,delta))
        row=ring_moment(z,6,LIMIT/(ratio*ratio))
        row[0]=ONE
        corr=power_root(ring_bound(z.b,N),64)
        self.ratio,self.row,self.bound=ratio,row,z.lam*corr

    def first(self,x,weight):
        pf=I(min(S,weight.lo))
        for _ in range(6):
            pf=pf.sqrt()
        ratio=self.ratio
        z=self.bound*power_root(poly(self.row,x/(ratio*ratio)),6)
        a=lower(self.ref*exp(self.price*x)*pf/z)
        if a.lo<=S:
            return ZERO
        u=(a-1)/(a+1)
        return lower(4*u*(1+u*u/3)/self.beta/(1-ratio))


def field_limit(st,N,xscale,d,seq,i):
    """Bound |<X>| from the positive-field secant of log Z_N."""
    if seq[i].lo<=0:
        return ONE
    vals=[S]
    for k in (4,16,32):
        if i+k>=len(seq):
            continue
        w=xscale.sqrt()*k/d
        ratio=upper(seq[i+k])/lower(seq[i])
        cost=st.m*xscale.sqrt()*(2*i+2+k)/d
        vals.append((2*(cost+(ratio-1)/(st.beta*N*w))).hi)
    demand(min(vals)>=0,"transverse magnetization")
    return I(min(vals))


def enhance(st,N,xscale,d,seq,rec):
    """Pointwise lower measure after conditioning on the oscillator readout."""
    beta=st.beta
    curve=Response(st,N)
    weights=modes(beta,8,rec["base"])
    out=[]
    for i,q in enumerate(seq):
        if q.lo<=0:
            out.append(q)
            continue
        x=xscale*I(i*i*S,(i+1)**2*S)/(d*d)
        gap=upper(x.sqrt())
        v=pair_floor(beta,gap,st.d)
        m1=I(max(curve.first(x,q).lo,v["first"].lo))
        X=field_limit(st,N,xscale,d,seq,i)
        cost=third(m1,gap,st.d,v["zz"],X)
        log_gain=response(m1,cost,weights)/(2*st.m)
        out.append(lower(q*exp(log_gain)))
    return out


def cube_root(x):
    demand(x.lo>0,"positive scale")
    return I(power_root(lower(x),3).lo-1,power_root(x,3).hi)


@lru_cache(maxsize=1)
def model():
    data=Domain()
    m=data.constants["alpha"]
    k=cube_root(data.t/data.constants["a6"])
    r=(2*data.t/(data.constants["B_cont"]*k)).sqrt()
    return data.d,data.t,1/(4*m.sqrt()),k,r


def measure(N,t,d,slots=64,cap=".40",point=None):
    """One size and temperature. The scaled readout z equals tau*q."""
    demand(type(N) is int and N>=64 and d>=1 and slots>0,"integer ring and quadrature")
    delta,T0,g,k,r=model()
    n=cube_root(I(N*S))
    if point is None:
        T=T0-pt(t)*r/n
        kind="crossing"
    else:
        demand(t is None,"absolute temperature or scaled offset")
        delta,T,g=map(pt,point)
        kind="rounded"
    m=1/(16*g*g)
    b=T.inv()
    scale=8*g*g/(k*n*n)
    rec=gauge(b,g,N,delta,cap=pt(cap))
    xscale=k/n
    st=Static(T,delta,m)
    seq,tail=source(st,N,xscale,d)
    ga,gb,sigmas,lower_sd=masses(rec,b,scale,d,slots)
    lo=envelope(enhance(st,N,xscale,d,seq,rec),ga,False)
    hi=envelope(seq,gb,True)
    high=[max(l,u) for l,u in zip(lo,hi,strict=True)]
    err=noise_error(seq,tail,b,scale,rec,d)
    env=Envelope(lo,high,err,d)
    meta=dict(kind=kind,t=t,N=N,grid=d,slots=slots,cap=cap,
              source_bins=len(seq),noise_bins=len(ga),gauge=packed(**rec),
              source_tail=[w.pair() for w in tail],
              error=[w.pair() for w in err],
              lower=[w.pair() for w in env.lo],upper=[w.pair() for w in env.high],
              **packed(delta=delta,T=T,g=g,k=k,r=r,tau=scale.sqrt(),
                       sigma_lower=lower_sd,sigma_min=sigmas[0],sigma_max=sigmas[-1],
                       E2=env.avg2))
    return env,meta


def bounds(env,depth=10):
    """Enclose Binder U on both sides and the raw difference away from zero."""
    three=3*ONE
    sign=-1 if env.above(three)[0] else 1
    lo,hi=(three,12*ONE) if sign<0 else (pt("1.01"),three)
    demand(env.above(lo)[0]>0,"lower kurtosis not certified")
    for _ in range(depth):
        p=mid((lo+hi)/2)
        if env.above(p)[0]:
            lo=p
        else:
            hi=p
    d1=lo
    num,margin=env.above(d1)
    lo,hi=(three,12*ONE) if sign<0 else (pt("1.01"),three)
    demand(env.below(hi)[1].hi<0,"upper kurtosis not certified")
    for _ in range(depth):
        p=mid((lo+hi)/2)
        if env.below(p)[1].hi<0:
            hi=p
        else:
            lo=p
    d2=hi
    at,value=env.below(d2)
    U=1-I(d1.lo,d2.hi)/3
    demand(num>0 and margin>0 and value.hi<0 and U.sign()==sign,"Binder bracket")
    if sign>0:
        test,gap=env.below(three)
        lower_gap=lower(-gap/env.high[0])
        aux=packed(witness=test,upper_gap=gap)
    else:
        l,h=ZERO,upper(env.high[2]/env.lo[0])
        for _ in range(depth+4):
            p=mid((l+h)/2)
            if env.above(three,p)[0]:
                l=p
            else:
                h=p
        lower_gap=l
        count,bound=env.above(three,l)
        demand(count>0 and bound>0,"strict moment margin")
        aux=dict(tiles=count,**packed(margin=I(bound)))
    demand(lower_gap.lo>0,"nonzero moment gap")
    proof=dict(tiles=num,raw=aux,**packed(margin=I(margin),a=at,below=value,
               kurtosis=I(d1.lo,d2.hi),U=U,abs_gap_lower=lower_gap))
    return sign,lower_gap,proof


SCRIPTS=tuple(dict.fromkeys((*CODES,*SOURCES,"crossing_roots_response","crossing_roots_gauge",
         "crossing_scaling_activity","crossing_scaling_response","crossing_scaling_measure",
         "crossing_scaling_samples")))
DEST=FOLDER.parent/"quadrature"
# N, cold scaled time t (None for absolute temperatures), grid denominator,
# variance quadrature slots, gauge cut, expected cold Binder sign.
JOBS={
    "crossing":((72,"2.46",420,80,".42",-1),
                (125,"3",320,80,".36",-1),
                (1000,"3",300,64,".25",-1)),
    "rounded":((150,None,280,64,".34",1),
               (350,None,280,64,".30",-1),
               (1000,None,300,64,".25",-1))
}


def pair(N,t,d,slots,cap,expect,verbose=False):
    matched=[]
    rows=[]
    for cold in (True,False):
        u=t if cold else "0"
        if t is None:
            point=(".04482",".16" if cold else ".214",".427")
            u=None
        else:
            point=None
        env,meta=measure(N,u,d,slots,cap,point=point)
        sign,gap,proof=bounds(env,12)
        demand(sign==(expect if cold else 1),"unexpected sign")
        rows.append(dict(**meta,proof=proof))
        tau=I(*map(scaled,meta["tau"]))
        matched.append((env,tau*tau,gap))
        if verbose:
            print(N,u,meta["T"][0][:12],"U",list(map(float,proof["U"])),flush=True)
    plan=samples(matched)
    demand(plan["detectors"],"at least one two-temperature sampling plan")
    if verbose:
        for v in plan["detectors"]:
            print(N,v["bits"],"bits. IID counts",*[v[k]["bernstein"]
                  for k in ("cold","hot")],flush=True)
    return dict(N=N,cold=rows[0],hot=rows[1],sampling=plan)


def run(task):
    audit=provenance(SCRIPTS,(FOLD,CHART,*inputs(TRACES,"weak",8)))
    rows=[pair(*row,verbose=True) for row in JOBS[task]]
    return dict(**audit,passed=True,task=task,rows=rows,
                scope="Finite periodic rings only. True single-time q, no photon cutoff. "
                      "No threshold in N or monotonicity is asserted. Each readout "
                      "plan assumes independent identically distributed equilibrium "
                      "samples per temperature and exact binning. Joint 95 percent "
                      "control applies to one preselected pair at one size.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--task",choices=JOBS,required=True)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    out=args.output or DEST/(args.task+".json")
    if out.exists():
        raise FileExistsError(out)
    write(out,run(args.task))
