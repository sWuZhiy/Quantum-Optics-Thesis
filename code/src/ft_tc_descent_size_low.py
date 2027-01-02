"""Controlled finite spin and oscillator probabilities at d=.38 with finite amplitude gates."""
import argparse
from math import lcm
import os
from pathlib import Path
if __name__=="__main__":
    for name in ("MKL_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[name]="1"

import numpy as np
from ft_tc_descent_cold import NAMES,trial,support,count,basis,interval,F,STOP,FAR,ground_above
from ft_tc_return_ice import no_root, determinant
from ft_tc_descent_size import (thresholds,GAIN,TARGET,variances,probabilities,quantum,
                                shots,CODE,write,provenance,inputs)
from ft_tc_return_size import (TRACES,Fredholm,CUT,series,pt,power,S,ONE,ZERO,I,box,
    positive,separation,value,upper,lower,exp,fmt,demand,far,shift,field_table,static,
    CAP,G_ERR,PRICE)


def gap_for(z):
    return pt(".000012" if z.t<F(".16") else ".00003")

HI = pt(".3125")
DX = ((".125",".050624979",".543063150488",1),(".195",".011710781",".542143050718",-1))

MODULES = tuple(dict.fromkeys((*NAMES,*CODE,"descent_size_low")))


def eight(d,l,r,q):
    m = (l+r)/2
    demand(count(8,d,m,q*m,True)==0,"inertia")
    den = lcm(10,d.denominator,q.denominator)
    return no_root(len(basis(8,True)),l,r,lambda x:determinant(8,d,x,q*x,den,True,False))


def anchor():
    d = F(".38")
    x = F(".050194541")
    h = F(".22404138")
    frame,u,s = trial(d,h)
    a,m = support(d,h,u,s)
    b = m+F(".00000001")
    checks = [eight(d,0,STOP,-8*b)]
    w = F(".000047")
    roots = [eight(d,0,x-w,-8*m),eight(d,x+w,STOP,-8*m)]
    checks.extend(ground_above(d,F(l),F(r),F(c),-4*m) for l,r,c,_ in FAR)
    demand(m>1/(4*(F(".8")+d)) and 16*m*m*F("1.5")>1,"global comparison")
    return dict(E7=str(a),h=str(h),M=[str(m),str(b)],vector=frame,
                checks=checks+roots,width=str(w),x=str(x),
                P0=[fmt(interval((x-w)*m).lo),fmt(interval((x+w)*b).hi)])


def reference38(t,xt,center,side,p0):
    z = Fredholm(TRACES,".38",t,"strong",8,0)
    x = pt(xt)
    gap_floor = gap_for(z)
    m0 = pt(".21")
    y = m0-value(z,m0,x)/x
    m = upper(y)+pt("1e-12")
    gap = separation(z,m-gap_floor,ZERO,CUT,ZERO)
    level = z.bracket(m,CUT)
    top = positive(level,ZERO,CUT)
    out = positive(z.bracket(m-gap_floor,CUT),HI*HI,CUT)
    guard = far(z,m-gap_floor)
    low = lower(y)-pt("1e-14")
    width = pt(".00016") if t==".125" else pt(".000006")
    order = z.bracket(low,CUT)
    roots = [positive(order,ZERO,x-width),positive(order,x+width,CUT)]
    mstar = I(low.lo,m.hi)
    gc = 1/(4*mstar.sqrt())
    gc_set = pt(center)+I(-G_ERR.hi,G_ERR.hi)
    demand(gc_set.lo<gc.lo<=gc.hi<gc_set.hi,"requested coupling")
    real = 1/(16*gc_set*gc_set)
    co = x+I(-width.hi,width.hi)
    p = mstar*co
    demand((p-p0).sign()==side,"orientation")
    demand(0<(m-real).hi<PRICE.lo//10, "far pressure")
    cert = dict(T=t,side=side,g_set=center,g=gc_set.pair(),g_star=gc.pair(),
                x_trial=xt,M_star=mstar.pair(),m_actual=real.pair(),
                x_star=co.pair(),P=p.pair(),excess=(p-p0).pair(),
                positive=top,separation=gap.pair(),outside=out,root_cells=roots,far=guard)
    return z,m,real,x,level,cert


def broad(z,m,v,x,level,k):
    cells = field_table(z,m,v,x,level,k)
    co = shift(level,x)
    tr = z.field(1,0,CUT)
    # Attach cells from |h|=.25 to .3125 before applying the remote tail.
    demand(CAP.hi<HI.lo and (HI*HI).hi<CUT.lo,"outer extent")
    mesh = [CAP.hi+(HI.lo-CAP.hi)*j//(4*k) for j in range(4*k+1)]
    for a,b in zip(mesh,mesh[1:]):
        h = I(a,b)
        u = h*h
        w = exp(-m*u*z.b)
        det = series(co,u-x)*u*power(w,8)
        floor = 1-w*(series(tr,u)-1)
        ceil = 1-w*z.rho
        demand(det.hi>=0 and floor.lo>det.hi and floor.lo<=ceil.hi,"determinant")
        energy = I(max(0,(det/ceil).lo),(det/(floor-det)).hi)+z.b*u*(v-m)
        cells.append((h*v.sqrt(),I(b-a),energy))
    return cells


def weights38(grid,z,m,v,n):
    masses,_ = static(grid,z,m,v,n)
    k = n*z.b*lower(gap_for(z)+v-m)
    demand(k.lo>0 and sum(w.lo for _,w,__ in grid)==HI.lo,"tail")
    tail = upper(exp(-k*HI*HI)/(2*k*HI)+HI*pt("3e-16"))
    return masses,tail


# Sizes in thousands; common guard width 0.0001 on the high side.
PROTOCOLS = ((700,".049",520),(800,".049",520),(900,".049",520),
             (1000,".049",520),(1000,".048",520),(1000,".0496",530),
             (1500,".048",520),(2000,".048",520),(2000,".04",520),
             (3000,".04",400),(5000,".04",400))


def classify(observations,platform,gate,minus):
    a = pt(gate)
    l,r = thresholds(pt(platform),minus,1)
    demand(0<a.lo<=a.hi<l.lo,"lower gate")
    score = 0
    for v in observations:
        x = pt(v).mag()
        score += int(x>=r.hi)-int(a.hi<=x<=l.lo)
    return (score>0)-(score<0)


def votes(z,rough,p0,ideal,side,job):
    size,gate,minus = job
    n = size*1000
    # Recheck the spatial transfer contraction before using the common factor.
    demand(exp(z.b*pt(".4")).hi<100*S and 99**100*2<100**100 and
           n>=10001 and 100*10**20<2**100,"finite ring factor")
    gain = ONE+I(-GAIN.hi,GAIN.hi)
    l,r = thresholds(p0,minus,1)
    a = pt(gate)
    margin = (ideal-r).lo if side>0 else min((ideal-a).lo,(l-ideal).lo)
    demand(margin>0,"noiseless amplitude discarded")
    neg,pos = (a/gain,l/gain),(r/gain,None)
    demand(neg[0].hi<neg[1].lo and neg[1].hi<pos[0].lo,"overlap")
    yes,no = (pos,neg) if side==1 else (neg,pos)
    widths = variances(z,n)
    rows,tail = rough
    scale = quantum(1/z.b)
    ok = lower(sum(w*probabilities(y,*yes,*widths)[0] for y,w in rows))
    bad = upper(scale*(tail+sum(w*probabilities(y,*no,*widths)[1] for y,w in rows)))
    total = upper(scale*(tail+sum(w for y,w in rows)))
    demand(0<min(ok.lo,bad.lo) and max(ok.hi,bad.hi)<=total.lo,"mass range")
    diff = ok.sqrt()-bad.sqrt()
    rate = lower(diff*diff/total) if diff.lo>0 else ZERO
    return dict(N=n,gate=gate,minus=minus,plus=1,edges=[l.pair(),r.pair()],
                ideal_slack=fmt(margin),correct=fmt(ok.lo),wrong=fmt(bad.hi),
                total=fmt(total.hi),majority=fmt((ok/(ok+bad)).lo),tail=fmt(tail.hi),
                rate=fmt(rate.lo),budget=shots(rate))


def collect(spec,p0):
    z,m,v,x,level,ref = reference38(*spec,p0)
    ideal = box(ref["P"]).sqrt()*(ONE+I(-GAIN.hi,GAIN.hi))
    layers = []
    for k in (32,64):
        grid = broad(z,m,v,x,level,k)
        prev = None
        data = []
        for job in PROTOCOLS:
            n = job[0]*1000
            if prev!=n:
                rough = weights38(grid,z,m,v,n)
                prev = n
            out = votes(z,rough,p0,ideal,spec[-1],job)
            data.append(out)
            if k==64:
                print(spec[0],job,out["budget"] and out["budget"]["count"],flush=True)
        layers.append(dict(panels=k,cells=len(grid),rows=data))
    for a,b in zip(layers[0]["rows"],layers[1]["rows"],strict=True):
        demand(pt(b["majority"]).lo>=pt(a["majority"]).lo-pt("1e-14").hi,"grid consistency")
    return dict(ref=ref,ideal=ideal.pair(),layers=layers,price=gap_for(z).pair())


def run():
    files = inputs(TRACES,"strong",8)
    info = provenance(MODULES,files)
    cold = anchor()
    p0 = box(cold["P0"])
    demand(p0.lo<pt(".010635").lo<p0.hi,"platform")
    demand(exp(pt("-32")).hi<2*pt("7e-15").lo,"normal tail bound")
    records = [collect(s,p0) for s in DX]
    pairs = []
    for i,rows in enumerate(zip(*(r["layers"][1]["rows"] for r in records),strict=True)):
        a,b = rows
        demand(all(a[k]==b[k] for k in ("N","edges","gate","minus","plus")),"shared test")
        result = dict(index=i,N=a["N"],gate=a["gate"],minus=a["minus"],plus=a["plus"])
        if a["budget"] and b["budget"]:
            result.update(shots=[s["budget"]["count"] for s in rows],
                          error=fmt(sum(pt(s["budget"]["error"]).hi for s in rows)))
        pairs.append(result)
    demand(info==provenance(MODULES,files),"input drift")
    return dict(**info,passed=True,numpy=np.__version__,threads=1,delta="0.38",
                gain_error=fmt(GAIN.hi),absolute_g_error=fmt(G_ERR.hi),
                one_sided_error=fmt(TARGET.hi),cold=cold,records=records,pairs=pairs,
                scope="Known-parameter paired sign control only. No minimum or estimator.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    path = p.parse_args().output
    demand(not path.exists(),"output exists")
    write(path,run())
