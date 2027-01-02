"""Cold all-branch pressure bounds from a seven-site trial frame and six-site inertia."""
import argparse
from fractions import Fraction as F
import gzip
import json
from math import factorial, isqrt, lcm
from pathlib import Path

import os
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"
import numpy as np
from ft_tc_crossing_strip_cold import (SOURCES, ground_above, interval, point, I, fmt,
    demand, exponential, certify, provenance, write, contiguous, determinant, basis,
    exclude_zero, count, blocks, bareiss)
from ft_tc_enclosure import S


CODE = (*SOURCES,"return_ice")
LEFT, RIGHT = map(F,(".39",".395"))
BETA, DEEP = F(16), F(23)
LOW, STOP = map(F,(".012",".032"))
FLOOR, CEILING = map(F,(".209",".211"))
TINY, COST, PRICE, PROBE = map(F,("1e-13","8e-9",".37","2e-7"))
WIDTH = F(".00046")
SECTIONS = [(STOP,F(".05"),F("2e-8"),F("1.129")),
            (F(".05"),F(".09"),F("1e-7"),F("1.08")),
            (F(".09"),F("1.5"),F("2e-6"),F(".913"))]
COUNT = 200
SCALE = 10**17
FRAME = 2*SCALE**3
DEFECT = F(1,10**24)


def model_x(d):
    u = F(".4")-d
    return u*(F("2.5715")-F("3.08")*u)


def cell_input(i):
    demand(0<=i<COUNT,"cell number")
    a,b = [LEFT+(RIGHT-LEFT)*j/COUNT for j in (i,i+1)]
    h = F(isqrt(int(model_x((a+b)/2)*10**12)),10**6)
    edge = model_x(a)+WIDTH
    demand(LOW<h*h<edge<STOP,"field domain")
    return a,b,h,edge


def raw(n,d,h):
    """Floating-point proposals only. All decisions below are integer or outward."""
    mat = np.zeros((1<<n,1<<n))
    for i,(a,m,_,links) in enumerate(basis(n,False)):
        mat[i,i] = float(a+d*m)
        mat[i,list(links)] = -float(h)/2
    return mat


def polish(v):
    """Integer Newton step (3 I - V V^T)V/2 near an orthonormal set."""
    gram = [[sum(x*y for x,y in zip(u,w)) for w in v] for u in v]
    return [[3*SCALE*SCALE*u[i]-sum(t*a[i] for t,a in zip(row,v))
             for i in range(128)] for row,u in zip(gram,v)]


def propose(a,b,h):
    mat = raw(7,(a+b)/2,h)
    _,v = np.linalg.eigh(mat)
    trial = polish([[round(float(y)*SCALE) for y in row] for row in v[:,:8].T])
    ground = []
    for d in (a,b):
        vals = np.linalg.eigvalsh(raw(6,d,h))
        if d==a:
            excited = [int(10**6*vals[i])-1 for i in (1,2,4,6,7,13)]
        ground.append(round(float(vals[0])*10**15))
    return dict(trial=trial,ground=ground,excited=excited)


def trial_bounds(a,b,h,frame):
    demand(len(frame)==8 and all(len(row)==128 and all(type(v) is int for v in row)
                                for row in frame),"trial dimensions")
    worst = 0
    for j,u in enumerate(frame):
        bound = sum(abs(sum(x*y for x,y in zip(u,w))-(FRAME**2 if i==j else 0))
                    for i,w in enumerate(frame))
        worst = max(worst,bound)
    demand(F(worst,FRAME**2)<DEFECT and DEFECT<F(1,4),"Gram bound")
    e = []
    for u in frame:
        diag,mag,link,norm = 0,0,0,0
        for i,(_,m,_,adj) in enumerate(basis(7,False)):
            v = u[i]**2
            norm += v
            mag += m*v
            diag += (i^(((i<<1)%128)|(i>>6))).bit_count()*v
            link += u[i]*sum(u[j] for j in adj)
        e.append([(F(2,5)*diag+d*mag-h*link/2)/norm for d in (a,b)])
    def ceil(q):
        return F(-((-q*10**9)//1),10**9)
    upper = [ceil(max(v-w-F(".8")-d for v,w,d in zip(row,e[0],(a,b)))) for row in e[1:]]
    return e[0],upper,worst


def six_bounds(a,b,x,anchor):
    ground = []
    for d,c in zip((a,b),anchor["ground"],strict=True):
        demand(type(c) is int,"ground proposal")
        l,r = F(c-5,10**15),F(c+5,10**15)
        demand(count(6,d,x,l,True)==0 and count(6,d,x,r,True)==1,"ground inertia")
        ground.append([l,r])
    lower = []
    for c,j,n in zip(anchor["excited"],(1,2,4,6,7,13),(1,2,2,1,6,51),strict=True):
        demand(type(c) is int,"excitation proposal")
        v = F(c,10**6)
        demand(v>1 and count(6,a,x,v)<=j,"excitation inertia")
        u = v-ground[-1][1]-b-F(".8")
        lower.append((n,F((u*10**9)//1,10**9)))
    return ground,lower


def thermal(a,b,x,lower,upper):
    """Use increasing (exp(-beta*s)-1)/beta even for positive s."""
    demand(all(s>0 for n,s in lower[4:]),"excitation remainder")
    margins = []
    for j in range(28):
        l = BETA+F(j,4)
        r = l+F(1,4)
        def ratio(t,s):
            return (exponential(-t*s)-1)/interval(t)
        seven = sum(ratio(l,s) for s in upper)
        six = sum(n*ratio(r,s) for n,s in lower[:4])
        rem = sum(n*exponential(-l*s) for n,s in lower[4:])
        gap = (seven-six)*interval(l)-rem
        u = sum(n*exponential(-min(l*s,r*s)) for n,s in lower)
        z,q = exponential(-l*(a+F(".8"))),exponential(-l*a)
        w = interval(r*PRICE*x)
        tiny = interval(3*DEFECT)/exponential(-r*(b+F(".8")))
        demand((seven-six).lo>0 and (w*z).hi<S,"interval conditions")
        rhs = (1+z*u)*(1/(1-q)+w+tiny*(1+z/(1-q)))/(1-w*z)-1
        margins.append((gap-rhs).lo)
    demand(min(margins)>0,"trial thermal balance "+str((a,fmt(min(margins)))))
    return fmt(min(margins))


def trial(a,b,h,anchor):
    x = h*h
    e7,up,worst = trial_bounds(a,b,h,anchor["trial"])
    e6,lo = six_bounds(a,b,x,anchor)
    m = [F(((v[0]-u-TINY)/x*10**14)//1,10**14) for v,u in zip(e6,e7)]
    demand(FLOOR<min(m)<=max(m)<CEILING-PROBE,"gain range")
    margin = thermal(a,b,x,lo,up)
    return m,dict(h=str(h),m=list(map(str,m)),gram=str(worst),thermal=margin,
                  six=[[n,str(t)] for n,t in lo],seven=list(map(str,up)))

def no_root(n,l,r,eval_at):
    """Recover a scaled determinant polynomial by exact forward differences."""
    values = [eval_at(F(j)) for j in range(n+2)]
    coeff,falling = [0]*(n+1),[1]
    for j in range(n+1):
        c,rem = divmod(values[0],factorial(j))
        demand(not rem,"forward difference")
        for k,v in enumerate(falling):
            coeff[k] += c*v
        values = [y-x for x,y in zip(values,values[1:])]
        falling = [x-j*y for x,y in zip([0]+falling,falling+[0])]
    demand(values==[0] and any(coeff),"polynomial degree")
    order = 0
    while not coeff[0]:
        coeff.pop(0)
        order += 1
    pieces,depth = exclude_zero(coeff,l,r)
    return [order,pieces,depth]


def ground6(d,l,r,slope):
    m = (l+r)/2
    demand(count(6,d,m,slope*m,True)==0,"ground threshold")
    den = lcm(10,d.denominator,slope.denominator)
    return no_root(len(basis(6,True)),l,r,lambda x:
                   determinant(6,d,x,slope*x,den,True,False))


def six_certificate(start,end,intercept,slope,rank):
    d = LEFT
    m = (start+end)/2
    demand(count(6,d,m,intercept+slope*m)==rank,"shifted rank")
    den = lcm(10,d.denominator,intercept.denominator,slope.denominator)
    # The signed orbit bases have x-independent positive diagonal weights.
    cells = []
    for size,projector in blocks(6):
        def at(x):
            mat = [[0]*size for _ in range(size)]
            for i,(p,s) in projector.items():
                a,u,odd,links = basis(6,False)[i]
                mat[p][p] += int(den*(a+d*u-intercept-slope*x))
                link = int(den*x/2) if odd else den//2
                for j in links:
                    if j in projector:
                        q,t = projector[j]
                        mat[p][q] -= s*t*link
            return bareiss(mat)
        cells.append(no_root(size,start,end,at))
    return dict(rank=rank,intercept=str(intercept),slope=str(slope),blocks=cells)


def uniform():
    gap = LEFT+F(".8")
    rate = [(1,1,F("1.26")),(2,2,F(".845")),(4,2,F(".01")),(6,1,F("-.41"))]
    large = [(7,6,F("1.585")),(13,51,F("1.96"))]
    first = [six_certificate(LOW,STOP,gap,-r-6*FLOOR,i) for i,n,r in rate]
    rest = [six_certificate(LOW,STOP,e,-6*FLOOR,i) for i,n,e in large]
    drift = F(".008")
    demand(drift>=6*(RIGHT-LEFT)/4 and gap-(F("1.26")+drift+6*FLOOR)*STOP>1,"drift")
    guard = []
    for j in range(56):
        l = BETA+F(j,8)
        y = (l+F(1,8))*STOP
        z = exponential(-l*gap)
        v = sum(n*(exponential(y*(r+drift))-1) for i,n,r in rate)/interval(y)
        v += (sum(n*exponential(-l*(e-RIGHT-F(".8"))) for i,n,e in large)+6*z)/interval(l*LOW)
        reserve = interval(COST-DEEP*STOP*COST*COST/2)+z*(interval(6*PRICE)-v)
        demand(reserve.lo>0,"thermal upper trace")
        guard.append([fmt(v.hi),fmt(reserve.lo)])
    demand(DEEP==23 and BETA==16 and
           63*exponential(-DEEP*(gap-F("1.27")*STOP)).hi < interval(DEEP*LOW*COST/2).lo
           and DEEP*LOW*COST<1,"cold limit")
    demand((exponential(-DEEP*gap)/(interval(DEEP)*(1-exponential(-DEEP*LEFT)))).hi
           <interval(TINY).lo,"cold lower")
    outside = []
    last = STOP
    for l,r,c,e in SECTIONS:
        demand(last==l and 0<c<e,"coverage")
        last = r
        cert = certify(4,l,r,e,-4*FLOOR,1,delta=LEFT)
        a = interval(BETA*c)
        margin = a/(1+a)-15*exponential(-BETA*e)
        demand(margin.lo>0,"far excitations")
        outside.append(dict(c=str(c),e=str(e),check=cert,margin=fmt(margin.lo)))
    demand(16*FLOOR**2*last>1,"norm tail")
    probe = certify(4,0,STOP,F("1.14"),-4*FLOOR,1,delta=LEFT)
    return dict(first=first,higher=rest,thermal=guard,outside=outside,probe=probe)


def cell(i,anchor):
    a,b,h,edge = cell_input(i)
    m,info = trial(a,b,h,anchor)
    checks = []
    for d,y in zip((a,b),m):
        checks.append([ground6(d,edge,STOP,COST-6*y),
                       ground_above(d,F(0),edge,F(0),-4*(y+PROBE)),
                       *[ground_above(d,l,r,c,-4*y) for l,r,c,_ in SECTIONS]])
    bp = BETA*10/11
    slack = 15*exponential(-bp*F("1.14"))/interval(4*bp)
    p = interval(edge*(max(m)+PROBE))+slack
    q = 10*(interval(edge*PROBE)+slack)
    z,v = exponential(-BETA*(F(".8")+a)),exponential(-BETA*a)
    gain = min((interval(y-1/(4*(F(".8")+d)))-z/(2*interval(a)*(1-v)*(1-v))).lo
               for d,y in zip((a,b),m))
    demand(gain>0,"nonzero displacement")
    return dict(delta=[interval(a).pair()[0],interval(b).pair()[1]],edge=str(edge),
                trial=info,checks=checks,P_max=fmt(p.hi),abs_Q_max=fmt(q.hi),gain_min=fmt(gain))

def run(path,generate):
    if generate:
        with gzip.open(path,"xt",encoding="ascii",newline="\n",compresslevel=5) as stream:
            for i in range(COUNT):
                a,b,h,_ = cell_input(i)
                item = propose(a,b,h)
                stream.write(json.dumps([i,item],separators=(",",":"))+"\n")
    info = provenance(CODE,[path])
    proof = uniform()
    rows = []
    with gzip.open(path,"rt",encoding="ascii") as stream:
        for i in range(COUNT):
            j,item = json.loads(next(stream))
            demand(i==j,"proposal order")
            rows.append(cell(i,item))
            if i%20==0:
                print("ice",i,flush=True)
        demand(not stream.read(),"trailing data")
    contiguous(rows,"delta",interval(LEFT).lo,interval(RIGHT).hi)
    demand(info["hashes"]==provenance(CODE,[path])["hashes"],"source drift")
    return dict(**info,passed=True,T=["0","0.0625"],delta=["0.39","0.395"],
                uniform=proof,rows=rows,numpy=np.__version__,generated=generate,
                frame_scale=str(FRAME),defect=str(DEFECT),
                scope="All maximizers in the stated cold strip only. No peak comparison.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--proposals",type=Path,required=True)
    cli.add_argument("--generate",action="store_true")
    args = cli.parse_args()
    demand(not args.output.exists(),"preserve record")
    if args.generate:
        args.proposals.parent.mkdir(parents=True,exist_ok=True)
        demand(not args.proposals.exists(),"preserve proposals")
    write(args.output,run(args.proposals.resolve(),args.generate))
