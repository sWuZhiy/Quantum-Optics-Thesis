"""Finite-ring optical detection by excluding both sides of a resonance window.

All gates act on independent copies of the same q-quadrature. The count
decisions can be correlated; risks are combined by a union bound.
"""
from functools import lru_cache
from itertools import accumulate
import argparse
from pathlib import Path

from ft_tc_crossing_roots_detect_reverse import (
    DEPS,TEMPS,H0,NEAR,PROOF,FILES,OUT,HERE,S,I,D,G,ZERO,ONE,pt,scaled,fmt,power,
    upper,lower,provenance,Distribution,load,encode,write,demand,decay,Mesh,factor,gain,
    shells,ULIM)
from ft_tc_crossing_roots_detect_count import best
from ft_tc_crossing_roots_detect import ALPHA

ANCHOR=1000000
UNIT=3125
BASES=(*DEPS,"crossing_roots_detect_count","crossing_roots_detect_band")


class Band(Distribution):
    def __init__(self,model,t):
        self.grid=Mesh(model,t,1600)
        self.t=t
        self.row=lru_cache(maxsize=48)(self.row)
        self.b=t.inv()
        self.step=self.grid.step
        a=factor(self.b,G,ANCHOR,D,H0,cap=ULIM)
        u=gain(self.b,G,ANCHOR,D,H0,conditioned=True)
        self.estimate=dict(gauge=a,kubo=u,full=gain(self.b,G,ANCHOR,D,H0),tail=shells(t))
        self.high=a["factor"]
        self.free=a["free"]
        self.bad=a["bad"]*a["free"]
        self.low=u["factor"]
        self.var=upper(16*G*G*a["variance"])
        self.bare=upper(16*G*G*u["base"])

    @lru_cache(maxsize=1_024)
    def err(self,n,m,k,hi,left):
        val=self.var if hi else self.bare
        b,sb=self.row(n if hi else m,hi)
        coeff=self.offsets(n,val.hi)
        s=0
        for i,e in enumerate(coeff):
            j=k-1-i if left else k+i
            if j<0 or j>=len(b):
                break
            s+=e*b[j]
        return I(-(-s//S))+I(sb[-1])*decay(32*S)

    def row(self,n,hi):
        # Raise the single-step interval endpoint to the integer n/UNIT.
        # All bases lie in [0,1]. Round in the same direction after each step.
        k,r=divmod(n,UNIT)
        demand(not r and k>0,"mesh of ring sizes")
        if k==1:
            v=self.grid.weights(n,hi)
        else:
            a=self.row((k//2)*UNIT,hi)[0]
            b=a if k%2==0 else self.row((k//2+1)*UNIT,hi)[0]
            v=([-(-x*y//S) for x,y in zip(a,b)] if hi else
               [x*y//S for x,y in zip(a,b)])
        return v,[0,*accumulate(v)]

    def window(self,n,m,l,r):
        # Symmetric event l < H < r, with r=None for an open right end.
        demand(m>=n>=ANCHOR and 0<l<1600 and (r is None or l<r<1600),"gate")
        y=self.step*l
        bound=r or 1600
        _,a=self.row(m,False)
        _,b=self.row(n,True)
        win=I(a[bound]-a[l])
        main=I(b[bound]-b[l])
        outside=I(a[-1])-win
        other=I(b[-1])-main
        def errors(hi):
            total=I(b[-1] if hi else a[-1])
            var=self.var if hi else self.bare
            out=self.err(n,m,l,hi,True)+total*decay(n*(y*y/var).lo)
            inside=self.err(n,m,l,hi,False)
            if r is not None:
                out+=self.err(n,m,r,hi,False)
                inside+=self.err(n,m,r,hi,True)
            return out,inside
        lo,li=errors(False)
        uo,ui=errors(True)
        # Ignore lower static masses beyond H0.
        p=self.low*I(max(0,(win-li).lo))
        q=self.low*I(max(0,(outside-lo).lo))
        tail=self.far(n)
        bad=self.bad*(NEAR*I(b[-1])+tail)
        k=l if r is None else r
        h=H0-k*self.step
        slip=decay((3*n*h*h/(16*G*G*self.b)).lo)
        pfar=ONE if r is None else slip
        qfar=slip if r is None else ONE
        P=self.high*NEAR*(main+uo)+self.free*tail*pfar+bad
        Q=self.high*NEAR*(other+ui)+self.free*tail*qfar+bad
        return I((p/(p+Q)).lo,(P/(P+q)).hi)


def prepare():
    model=load(HERE/"nodes.json.gz")
    return [Band(model,pt(t)) for t in TEMPS]


# The first gate keeps a bounded interval, the second counts the upper tail.
GATES=((700,1340),(1170,None))
GOALS=(
 (1_000_000,".370",".412",".14",".23"),
 (1_500_000,".345",".430",".115",".24"),
 (2_000_000,".321",".445",".098",".25"),
 (3_000_000,".285",".469",".08",".28"),
 (5_000_000,".240",".524",".055",".35"),
 (7_500_000,".205",".586",".040",".44"),
 (10_000_000,".18",".65",".03",".52"),
 (15_000_000,".15",".76",".017",".65"),
 (20_000_000,".13",".84",".009",".74"),
 (25_000_000,".105",".90",".006",".81"),
 (40_000_000,".075",".965",".001",".925"),
)
END=200_000_000


def tests(jobs,err):
    a,b,c,d=jobs
    x,y=GATES
    rows=((a,x,False),(b,x,True),(c,x,True),(d,x,False),(c,y,False),(b,y,True))
    # Enlarge gates when an ideal sample should fall outside, and erode
    # them when it should land inside. Ideal readings remain independent.
    for job,(l,r),inside in rows:
        p=err if inside else -err
        yield job,(l+p,None if r is None else r-p),inside


def slab(jobs,n,m,err):
    return [a.window(n,m,*gate) for a,gate,side in tests(jobs,err)]


def forever(jobs,n,err):
    items=[]
    for job,(l,r),inside in tests(jobs,err):
        z=job.grid
        prices=[]
        for j,v in enumerate(z.values):
            if r is None:
                margin=(j-l if inside else l-j-1)
            elif inside:
                margin=min(j-l,r-j-1)
            else:
                margin=max(l-j-1,j-r)
            dist=max(margin,0)*z.step
            prices.append(v.lo+(dist*dist/job.var).lo)
        p0=min((job.b*h["D"]-z.ell).lo for h in job.estimate["tail"])
        cut=min(min(prices),p0)
        core=I(sum(u for i,u in enumerate(job.row(n,False)[0]) if z.values[i].hi<=cut))
        top=I(sum(decay(n*v).hi for v in prices))
        full=job.estimate["full"]["factor"]
        risk=upper((job.high*NEAR*top+job.free*job.far(n))/(full*core)+job.bad)
        demand(cut>0 and risk.hi<S,"asymptotic classification")
        items.append(I(S-risk.hi,S) if inside else I(0,risk.hi))
    return items


def test(row,aim):
    a,b,c,d,e,f=row
    l,h,r,u=map(scaled,aim[1:])
    return (max(a.hi,d.hi)<=l and min(b.lo,c.lo)>=h and e.hi<=r and f.lo>=u)


def split(jobs,n,m,aim,err):
    x=slab(jobs,n,m,err)
    if test(x,aim):
        return [dict(first=n,last=m,prob=x)]
    k=(n+m)//(2*UNIT)*UNIT
    demand(n<k<m,"subdivision at "+str(n)+" "+str([v.pair()[0][:8]+"/"+v.pair()[1][:8] for v in x]))
    return split(jobs,n,k,aim,err)+split(jobs,k,m,aim,err)


def mesh(jobs,goals,err):
    rows=[]
    for j,aim in enumerate(goals):
        m=goals[j+1][0] if j+1<len(goals) else END
        y=split(jobs,aim[0],m,aim,err)
        print(aim[0],len(y),flush=True)
        rows.append(y)
    final=forever(jobs,END,err)
    demand(test(final,goals[-1]),"tail probabilities "+str([x.pair() for x in final]))
    return rows,final

CLEAN=(2750,660,310,140,57,32,21,11,7,5,3)
NOISY=(
 (2_000_000,".350",".415",".12",".23"),
 (3_000_000,".315",".440",".095",".255"),
 (5_000_000,".265",".495",".075",".315"),
 (7_500_000,".225",".560",".06",".39"),
 (10_000_000,".20",".625",".045",".46"),
 (20_000_000,".145",".81",".022",".66"),
 (40_000_000,".09",".94",".005",".85"),
)
ROBUST=(1150,300,90,42,26,10,5)
DETECTION=pt(".4")


def certify(goal,k,err):
    n=goal[0]
    l,h,r,u=map(pt,goal[1:])
    demand(0<l.hi<h.lo<S and 0<r.hi<u.lo<S,"separation")
    a,i=best(k,[h,h],[l,l])
    b,j=best(k,[u],[r])
    # Extra instrument error in q units, not a second vacuum-noise term.
    noise=(err*pt(".0001")) if err else ZERO
    rate=n*noise*noise/(16*G*G*DETECTION*DETECTION)
    extra=8*k*decay(rate.lo) if err else ZERO
    return dict(first=n,shots=k,counts=[i,j],event=a,upper=b,error=noise,
                allowance=extra,failure=upper(a+b+extra))


def line(jobs,goals,shots,err):
    slabs,asym=mesh(jobs,goals,err)
    table=[]
    for j,(goal,m) in enumerate(zip(goals,shots,strict=True)):
        v=certify(goal,m,err)
        demand(v["failure"].hi<ALPHA.lo,"sampling "+str(v["first"]))
        demand(all(test(vector["prob"],goal) for seg in slabs[j:] for vector in seg)
               and test(asym,goal),"all later sizes")
        table.append(dict(**v,terms=list(goal[1:]),segments=slabs[j]))
    rows=[v for p in slabs for v in p]
    demand(rows[0]["first"]==goals[0][0] and rows[-1]["last"]==END and
           all(x["last"]==y["first"] for x,y in zip(rows,rows[1:])),"integer size cover")
    return dict(error=err,forever=asym,table=table)


def run():
    jobs=prepare()
    a=line(jobs,GOALS,CLEAN,0)
    b=line(jobs,NOISY,ROBUST,20)
    return dict(**provenance(BASES,FILES),passed=True,delta=D.pair(),g=G.pair(),
                T=list(TEMPS),classes=["low","high","middle","low"],
                mesh=jobs[0].grid.m,step=jobs[0].step.pair(),unit=UNIT,
                modes=encode([j.estimate for j in jobs]),gates=GATES,
                clean=encode(a),noisy=encode(b),scale=DETECTION.pair(),tail_start=END,
                scope="Independent thermal samples. Keep a bounded optical window for "
                      "the first gate. Counts and repetitions cover every larger ring. "
                      "Noisy rows also allow a uniform absolute error in H or the "
                      "stated additional two-sided sub-Gaussian tails in q.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
