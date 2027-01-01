"""One macroscopic well on an unbroken temperature interval.

Interpolate signed Fredholm comparisons in beta. Use Bernstein coefficients
in beta and in the spectral multiplier, and interval polynomial bounds in
x. The absolute alias budget applies to the final comparison at fixed x,
not to fitted zeros or numerically estimated derivatives.
"""
import argparse
from functools import lru_cache
import gzip
import json
from math import comb
from pathlib import Path

from ft_tc_crossing_single_nodes import (
    N,BASE,PRICE,WIDTH,center,hashes,DELTA,roots,FILES,inputs
)
from ft_tc_crossing_single import (
    I,S,ONE,ZERO,pt,power,exp,taylor_exp,series,fmt,mul,demand,fields,
    provenance,write,verified,SOURCES
)
from ft_tc_rectangle import dct
from ft_tc_crossing_fredholm import upper,pm

CODES=tuple(dict.fromkeys((*SOURCES,*FILES,"crossing_single_band","rectangle")))
X=pt(".532")
# 9 minors. Powers 0 through Q-1 followed by a compressed last coefficient.
Q=44
WIDTH_X=Q+1
SIZE=WIDTH_X*20
ERROR=pt("1e-10")


def location(folder,i):
    return folder/str(i%4)/(str(i)+".json.gz")


def read(folder,traces,i):
    data=json.loads(gzip.decompress(location(folder,i).read_bytes()))
    demand(data["base"]==BASE and data["hashes"]==hashes(traces) and
           data["degree"]==26 and data["index"]==i and data["nodes"]==N and
           data["centre"]==center(i).pair() and data["radius"]==WIDTH.pair() and
           data["delta"]==DELTA.pair() and data["seed"] is None,"minor provenance")
    return data["values"]


def reduce_power(a):
    return a[:Q]+[series(a[Q:],I(0,X.hi))]


def data_at(node,b):
    e=[[I(*v) for v in row] for row in node]
    a,c=fields(e,b,X)
    # The ninth row in fields is an interval between zero and an upper
    # bound; for interpolation we need the analytic majorant itself.
    dyn=[ZERO,*a[1][1:]]
    a[9]=[v/7 for v in mul(a[8],dyn)]
    c[9]=[(v+w)/7 for v,w in zip(mul(c[8],dyn),mul(a[8],c[1]),strict=True)]
    out=[]
    for j in range(10):
        y=(9-j)*PRICE*b
        z=taylor_exp(y,52)
        demand((y*X).hi<54*S,"exp")
        z.append(I(0,(z[-1]*y/53/(1-y*X/54)).hi))
        v=mul(z,a[j])
        w=mul(z,c[j])+[ZERO]
        if j<9:w=[p-PRICE*b*j*h for p,h in zip(w,v,strict=True)]
        out.extend(reduce_power(v))
        out.extend(reduce_power(w))
    demand(len(out)==SIZE,"powers")
    return out


@lru_cache(maxsize=2)
def bernstein(n=N):
    """From root samples to Bernstein controls on the full segment."""
    transform=dct(n)
    rows=[]
    D=n-1
    for i in range(n):
        val=[ZERO]*n
        for k in range(n):
            num=sum((-1)**(k-j)*comb(2*k,2*j)*comb(D-k,i-j)
                    for j in range(max(0,i-D+k),min(i,k)+1))
            val=[x+v*num/comb(D,i) for x,v in zip(val,transform[k])]
        demand(sum(val).lo<=S<=sum(val).hi,"constant interpolation")
        rows.append(val)
    return rows


def cut(rows):
    a,b=[rows[0]],[rows[-1]]
    while len(rows)>1:
        rows=[[(u+v)/2 for u,v in zip(x,y)] for x,y in zip(rows,rows[1:])]
        a.append(rows[0]);b.append(rows[-1])
    return a,b[::-1]


@lru_cache(maxsize=128)
def subweights(level,index):
    if not level:return bernstein()
    return cut(subweights(level-1,index//2))[index%2]


def dot(weights,raw):
    # Interval matrix row times vector, with a single outward rounding.
    l=[0]*SIZE
    h=[0]*SIZE
    for x,row in zip(weights,raw,strict=True):
        a,b=x.lo,x.hi
        for k,v in enumerate(row):
            c,d=v.lo,v.hi
            if a>=0:
                l[k]+=a*c if c>=0 else b*c
                h[k]+=b*d if d>=0 else a*d
            elif b<=0:
                l[k]+=a*d if d>=0 else b*d
                h[k]+=b*c if c>=0 else a*c
            else:
                l[k]+=min(a*d,b*c)
                h[k]+=max(a*c,b*d)
    return [I(u//S,-(-v//S)) for u,v in zip(l,h)]


def separated(coeff,left,right,result,depth=0):
    """Horner on [left,right], retaining only lower coefficients."""
    u=0
    for a in reversed(coeff):
        u=a.lo+u*(left if u>=0 else right)//S
    if u>0:
        result[0]=min(result[0],u)
        result[1]+=1
        return
    m=(left+right)//2
    v=0
    for a in reversed(coeff):v=a.lo+v*m//S
    if v<=0 or depth>=32:
        raise ArithmeticError(("negative",fmt(m),fmt(v)))
    separated(coeff,left,m,result,depth+1)
    separated(coeff,m,right,result,depth+1)


@lru_cache(maxsize=64)
def factors(lo,hi):
    # Interpolate 1+c*x between the two chosen straight lines.
    # For each power x^k, all samples share its polynomial in c.
    demand(0<=lo<=hi,"multiplier")
    u,v=I(lo),I(hi)
    vals=[]
    for k in range(10):
        w=[]
        for i in range(10):
            t=ZERO
            for j in range(max(0,k+i-9),min(k,i)+1):
                t+=power(u,k-j)*power(v,j)*comb(i,j)*comb(9-i,k-j)/comb(9,k)
            w.append(t)
        vals.append(w)
    return vals


def collect(rows):
    # Sum (-1)^j A_j(x) (1+c x)^j as a polynomial in c (without x^k).
    out=[]
    for k in range(len(rows)):
        a=[ZERO]*WIDTH_X
        for j in range(k,len(rows)):
            q=(-1)**j*comb(j,k)
            a=[u+v*q for u,v in zip(a,rows[j])]
        out.append(a)
    return out


def combine(parts,weights):
    ans=[ZERO]*(WIDTH_X+9)
    for k,(row,w) in enumerate(zip(parts,weights)):
        if not w.hi:continue
        for t,v in enumerate(row):
            ans[t+k]+=w*v
    return ans


def prove_row(samples,rule,result):
    rows=[samples[i:i+WIDTH_X] for i in range(0,SIZE,WIDTH_X)]
    pressure,slopes=rows[::2],rows[1::2]
    down=collect(pressure)
    up=collect(pressure[:-1])
    grad=collect(slopes)
    span=0
    for last,c,h in rule:
        vals=factors(c,h)
        lower=combine(down,[a[0] for a in vals])
        upper_bound=combine(up,[a[-1] for a in vals])
        # Each constant term at x=0 is identically zero, before
        # interpolation, including both corrections involving E8.
        lower[1]-=ERROR
        upper_bound[1]+=ERROR
        try:
            separated(lower[1:],0,last,result)
            separated([-a for a in upper_bound[1:]],0,last,result)
        except ArithmeticError as err:
            raise ArithmeticError((last/S,c/S,h/S,"threshold",*err.args))
        for i in range(10):
            a=combine(grad,[w[i] for w in vals])
            a[0]-=ERROR
            try:separated(a,span,last,result)
            except ArithmeticError as err:
                raise ArithmeticError((last/S,c/S,h/S,"slope",i,*err.args))
        span=last
    demand(span==X.hi,"field join")


def budget():
    # 8-ellipse for all 8 inverse-temperature intervals.
    # |beta|<7.2, Im<1, Re>1.48, |beta|-Re<.34.
    b=pt("7.2")
    v=b*X.sqrt()/2
    c=2*exp(pt(".34")/5+b*DELTA/2)/pt(".99")
    r=c*(exp(v)+exp(-v))/2
    demand(r.hi<20*S and (exp(b*PRICE*X)).hi<4*S,"complex majorant")
    # |E_j|<=20^j/j!, |E'_j|<=7j 20^j/j!.
    # For A_j/x use the derivative including a possible 0.32*j.
    # A safe bound also covers any Bernstein control in c.
    lim=0
    for j in range(10):
        lim+=4**(9-j)*20**j*2**j*100
    demand(lim*(4*8)*S<ERROR.lo*(8-1)*8**N,"alias margin")
    return lim

def samples(folder,traces,i):
    return [data_at(f,center(i)+WIDTH*x)
            for x,f in zip(roots(N),read(folder,traces,i),strict=True)]


def rule(points):
    return [(pt(x).lo,pt(c).lo,pt(h).lo) for x,c,h in points]


def check_one(raw,level,index,layout):
    weights=subweights(level,index)
    result=[S,0]
    js=[0,N-1,*range(1,N-1)]
    for j in js:
        try: prove_row(dot(weights[j],raw),layout,result)
        except ArithmeticError as exc:
            raise ArithmeticError((j,*exc.args))
    return fmt(result[0]),result[1]
def plan(i):
    if i<6:
        yield 0,0,rule([(".532","0",".295" if i<5 else ".16")])
    elif i==6:
        for j in range(2):
            yield 1,j,rule([(".532",".007" if j else "0",".149")])
    else:
        for j,c in enumerate((".012",".014",".018",".020",".024",".0275",".032",".0356")):
            if j<4:
                options=[(".532",c,".13")]
            else:
                options=[(".164",c,".13"),(".190",".025" if j<6 else ".029",".13"),
                         (".23",".020",".13"),(".532","0",".13")]
            if j==7:options.insert(1,(".176",".032",".13"))
            yield 3,j,rule(options)

def run(folder,traces,single):
    demand(verified(single)["passed"],"endpoint checks")
    m=PRICE
    high=center(7)+WIDTH
    low=center(0)-WIDTH
    demand(8*m.lo>low.hi and (16*m*m*X).lo>S,"norm and high-T joins")
    # w*Tr(P) <= (1+.30 X) 2 exp(beta*(1/(16m)+m Delta^2)).
    tail=(1+pt(".30")*X)*2*exp(high*(1/(16*m)+m*DELTA*DELTA))
    demand(tail.hi<8*S,"derivative remainder")
    major=budget()
    data=[]
    files=[*inputs(traces,"weak",8),single,*(location(folder,i) for i in range(8))]
    for i in reversed(range(8)):
        raw=samples(folder,traces,i)
        a,b=center(i)-WIDTH,center(i)+WIDTH
        if i>0:demand(a.lo==a.hi==(center(i-1)+WIDTH).hi,"panels")
        parts=[]
        for level,j,layout in plan(i):
            demand(0<=j<2**level and j==len(parts)
                and all(0<=p<q<=pt(".3").hi and 0<z<=X.hi for z,p,q in layout)
                and all(x[0]<y[0] for x,y in zip(layout,layout[1:])),"rule")
            margin,count=check_one(raw,level,j,layout)
            print(i,j,count,margin[:12],flush=True)
            parts.append(dict(level=level,i=j,lower=margin,tiles=count,
                        rule=[[fmt(v) for v in point] for point in layout]))
        demand(all((1<<p["level"])==len(parts) for p in parts),"segment tiling")
        data.append(dict(index=i,beta=[fmt(a.lo),fmt(b.hi)],segments=parts))
    return dict(**provenance(CODES,files),passed=True,delta=DELTA.pair(),cost=m.pair(),
             upper_beta=fmt(high.hi),X=X.pair(),U=tail.pair(),N=N,majorant=major,
             interpolation_error=fmt(ERROR.hi),panels=data,
             scope="Strict D_x>0, 0<=x<infinity and T>=.16 at Delta=.04482 and g=.427.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("input","traces","single","output"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    if a.output.exists():raise FileExistsError(a.output)
    write(a.output,run(a.input.resolve(),a.traces.resolve(),a.single.resolve()))
