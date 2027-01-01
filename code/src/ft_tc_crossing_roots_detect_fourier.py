"""Uniform characteristic-function damping from unflipped classical segments.

No boson cutoff or complex-temperature interval arithmetic is used. Dynamic
insertions are charged to the real-pressure increment at a nearby coupling.
"""
import argparse
from functools import lru_cache
from math import comb
from pathlib import Path

from ft_tc_crossing_roots_detect_cubic import (
    I,S,ZERO,ONE,D,G,K0,X,H0,H1,TR,FAR,MLOW,SLOPE,NEAR2,FILES,OUT,HERE,PROOF,
    Static,outer,scaled,pt,fmt,power,demand,lower,upper,mid,load,write,provenance,
    prove,verified,box,expminus,encode,reference,ln,thermal_requirement,DESIGN,
    accepted,prepare,PI)

J=pt(".2")
CENTER=pt(DESIGN["exit"][0]).inv()
HALF=pt(".000020")
L=1024
A=pt(".02775")
B=pt(".233")
T0=pt(".0037")
MU=pt(".00000144")
FLOOR=pt("4.96e-9")
FIRST=19000000000
MARGIN=pt("1e-50")
SCALE=pt("1625")
SHIFT=pt("6500")
MAXR=pt("1.754")
SOURCE=(*PROOF,"crossing_roots_detect_pressure","crossing_roots_detect_joint",
        "crossing_roots_detect_cubic","crossing_roots_response","crossing_scaling_response",
        "crossing_roots_detect_modes","crossing_roots_detect_fourier")


@lru_cache(maxsize=None)
def step(l,r,final):
    """Moment transition. Common exponential and additive constants cancel."""
    energy=-J*(l*r)-(ZERO if final else D*r/2)
    psi,u=reference(CENTER)
    scalar=(-CENTER*energy-psi).exp()
    x=energy-u
    return tuple(tuple(scalar*comb(i,j)*power(x,i-j) for j in range(i+1))
                 for i in range(5))


def advance(row,l,r,final=False):
    return [sum(p*q for p,q in zip(col,row)) for col in step(l,r,final)]


def combine(y):
    return [sum(v) for v in zip(*y,strict=True)]


def blocks(boundary,limit=L):
    sign=(-1,1)
    table={boundary:[ONE,ZERO,ZERO,ZERO,ZERO]}
    for n in range(1,limit+1):
        table={r:combine(advance(v,l,r) for l,v in table.items()) for r in sign}
        for r in sign:
            total=combine(advance(v,l,r,True) for l,v in table.items())
            demand(total[0].lo>0,"open-chain trace")
            h,y,z,t=[p/total[0] for p in total[1:]]
            h2=h*h
            var=y-h2
            third=z-3*y*h+2*h2*h
            fourth=t-4*h*z+6*h2*y-3*h2*h2
            yield n,r,var,third,fourth


def validate_blocks():
    """Uniform temperature transfer of the second and fourth moments."""
    rows=[]
    for left in (-1,1):
        cert=[]
        for length,right,var,third,fourth in blocks(left):
            span=2*((length+1)*J+length*D/2)
            tilt=(HALF*span).exp()
            bot=(var-HALF*I(third.mag()))/(1+HALF*HALF*tilt*var/2)
            bot-=(HALF*tilt*var)*(HALF*tilt*var)
            pair=tilt*tilt*(2*fourth+6*var*var)
            damping=lower(bot-T0*T0*pair/24)
            gap=lower(damping-A*length+B)
            demand(var.lo>0 and fourth.lo>0 and damping.lo>0 and gap.lo>0,
                   "block damping "+str((left,length,right))+" "+str(gap.pair()))
            cert.append(dict(length=length,right=right,var=var,third=third,fourth=fourth,
                         damping=damping,gap=gap))
        smallest=min(cert,key=lambda x:x["gap"].lo)
        weakest=min(cert,key=lambda x:x["damping"].lo)
        rows.append(dict(left=left,checked=len(cert),smallest=smallest,weakest=weakest,
                         final=cert[-2:]))
    return rows


def pressure(model,b):
    """Bound log Z(g exp(mu)) - log Z(g) via a global static floor."""
    t=1/b
    om=(-2*MU).exp()
    demand((b-CENTER).mag()<=HALF.lo and (K0*om).lo>=MLOW.hi
           and t.hi-t.lo<MARGIN.lo,"temperature and coupling")
    f=Static(model,t,pt(".0048"))
    row=f.level(om,-FLOOR,ZERO,ZERO)[0]
    leaves=prove(row,ZERO,X,1)
    edges=outer(mid(t))
    # Common normalization absorbs the zero-field pressure. Upper: free path;
    # lower: integrate 0 <= h <= 1/sqrt(N) with y1 >= 1.
    free=((b/2).exp()-(-b/2).exp())/b
    width=H0*NEAR2+TR*(H1-H0+1/(FIRST*b*SLOPE))
    extra=ln(free*width*(b*K0).exp()*(FIRST*ONE).sqrt())
    demand(extra.lo>S and (FAR-MARGIN).lo>0 and
           2*power(pt(".9"),1024).hi<(NEAR2-1).lo,"static ratio")
    rate=upper((b*FLOOR+extra/FIRST)/MU)
    loss=(3*A+B)/2+1/(b*b)
    bulk=A-(A+B)/(L+1)
    demand((T0*T0*loss/2).hi<=MU.lo,"generating range")
    v=lower(bulk-(A+B)/FIRST-loss*rate)
    demand(v.lo>0,"spectral damping")
    return dict(b=b,leaves=leaves,outer=edges,slope=rate,loss=loss,damping=v)


LAST=4100000000000


def spectral():
    # Integral of exp(-u^2/2) up to MAXR. A positive last Taylor term
    # is an upper bound by the sign of the remainder on the negative axis.
    u=MAXR*MAXR/2
    p=ONE
    total=ONE
    for i in range(1,33):
        p=-u*p/i
        total+=p/(2*i+1)
    center=upper(MAXR*(2/PI).sqrt()*total)
    # The negative part of sin(ry) is at most min((MAXR*y-pi)_+,1).
    step=pt(".001")
    correction=ZERO
    demand((MAXR*step*1700).hi<PI.lo,"sine support")
    for i in range(1700,8000):
        y=step*i
        z=MAXR*(y+step)-PI
        if z.hi<=0:
            continue
        r=I(min(S,z.hi))
        correction+=step*r*expminus(y*y/2)/y
    correction+=expminus(32*ONE)/64
    correction=upper(correction*4/PI)
    cutoff=SCALE*T0
    tail=upper(2/PI*expminus(cutoff*cutoff/2)/(cutoff*cutoff))
    loss=expminus(SHIFT*SHIFT/(2*SCALE*SCALE))
    success=upper((center+correction+tail)/(1-loss))
    demand(success.hi<scaled(".95"),"sine majorant")
    return dict(center=center,correction=correction,tail=tail,loss=loss,success=success)


def rates(model,work):
    out=[]
    for tasks in work["tasks"][:3]:
        rows=[pressure(model,1/t["T"]) for t in tasks]
        out.append(dict(rows=rows,rate=lower(sum(x["damping"] for x in rows))))
    return out


def necessary(work,rates):
    q=work["q"]
    low=thermal_requirement(work)["lower_total"]
    demand(low>=FIRST,"exchange coverage")
    v=rates[0]["rate"]
    radii=[upper((q*n/20+SHIFT)/(v*n).sqrt()) for n in (FIRST,LAST)]
    demand(max(t.hi for t in radii)<MAXR.lo,"standardized width")
    return dict(first=FIRST,last=LAST,exchange=low,rate=v,radii=radii,
                ratio=MAXR,n_minimum=LAST+1,bounds=spectral())


def tilted(z,width,n):
    """Multiply a one-sided Chernoff bound by a convolution correction."""
    cutoff=SCALE*T0
    margin=SHIFT/SCALE-SCALE*z
    demand(z.lo>0 and margin.lo>0 and n>=FIRST,"smoothing")
    density=1/(2*PI*width*n).sqrt()+expminus(cutoff*cutoff/2)/(PI*SCALE*cutoff)
    normalizer=1-expminus(margin*margin/2)
    return upper(density*(z*SHIFT).exp()/(z*normalizer))


def risks(entries,exits,table,n,m):
    risk=ZERO
    parts=[]
    for i,work in enumerate((entries,exits)):
        row=accepted(work,n)
        z=work["z"]
        factors=[ONE,ONE] if i==0 else [tilted(z,x["rate"],n*m) for x in table[1:]]
        energy=[upper(k*expminus(n*m*z*q)) for q,k in zip(row["excess"],factors)]
        total=upper(sum(energy)+sum(row["signal"]))
        risk+=total
        parts.append(dict(heat=row["heat_ratio"],light=row["photon_ratio"],
                          signal=row["signal"],excess=row["excess"],factors=factors,
                          energy=energy,total=total))
    return dict(n=n,m=m,entry=parts[0],exit=parts[1],risk=upper(risk))


def compute(model):
    keys=("entry","exit")
    tasks=[prepare(model,k,DESIGN[k]) for k in keys]
    table=rates(model,tasks[1])
    return tasks,table


def run():
    blocks_result=validate_blocks()
    print("endpoint checks",sum(x["checked"] for x in blocks_result),flush=True)
    model=load(HERE/"nodes.json.gz")
    tasks,table=compute(model)
    low=necessary(tasks[1],table)
    print("necessary",low["n_minimum"],low["bounds"]["success"].pair()[1][:10],flush=True)
    rows=[]
    for m,k in ((1,7050),(4,1850),(16,560),(64,235),(256,165),(1024,160)):
        n=k*10**9
        row=risks(*tasks,table,n,m)
        print(n,m,row["risk"].pair()[1][:10],flush=True)
        demand(row["risk"].hi<scaled(".05"),"insufficient confidence")
        rows.append(row)
    constants=dict(beta=CENTER,half=HALF,L=L,A=A,B=B,max_time=T0,mu=MU,floor=FLOOR,
                   sigma=SCALE,shift=SHIFT)
    ref=verified(OUT/"cubic.json")
    for x,y in zip(tasks,ref["sides"],strict=True):
        demand(all(encode(x[s])==y[s] for s in ("edge","q","p","t","tau","z","v")),
               "paired-temperature design")
    return dict(**provenance(SOURCE,[*FILES,OUT/"cubic.json"]),passed=True,
                delta=D.pair(),g=G.pair(),constants=encode(constants),blocks=encode(blocks_result),
                frequencies=encode(table),necessary=encode(low),sufficient=encode(rows),
                scope="Fourier bounds on direct energy-difference sampling in the second "
                "joint protocol. For every N >= first the necessary product m*N exceeds "
                "last. The single-repetition bound extends to smaller N by exchange. "
                "Each sufficient row allows any larger N.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
