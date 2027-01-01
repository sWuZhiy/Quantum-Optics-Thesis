"""Uniform all-temperature guard for the entire inner longitudinal band.

Use a certified lower quadratic for the cost on the varying tricritical
line. Interpolate after inserting the cost, so the common first derivative
with respect to Delta cancels before interval evaluation.
"""
import argparse
import gzip
import json
from pathlib import Path
from ft_tc_crossing_band_nodes import DLO,GHI,CENTER,RAD,ND,NAMES,point,sources
from ft_tc_crossing_exact import (
    CODE,Cold,Panel,SEAMS,HI,BASE,N,axes,roots,alias,pencils,HOT,trace_path,
    path,mid,scaled,fmt,pt,pm,S,I,ONE,ZERO,transform,derivative,dot,positive,
    box,verified,provenance,write,demand,Ring
)
from ft_tc_crossing_scaling_region import Domain,CODES,CHART,FOLD,REGION
from ft_tc_upper_bounds import cos_lower

SOURCES=tuple(dict.fromkeys((*CODE,*NAMES,*CODES,"crossing_scaling_region","crossing_band")))
LOW,HIGH=pt(".21388878"),pt(".21390875")
OUT0,OUT1=pt(".209"),pt(".219")
CORE=pt(".341907412337136897")
LIN=pt("-.77597623297203")
QUAD=pt("2.34")
UNDER=pt("1e-11")
NEAR=pt("9e-12")
K=1/(16*GHI*GHI)


def cost(d):
    x=d-CENTER
    return CORE+LIN*x+QUAD*x*x-UNDER


def quadratic():
    a=Domain()
    ref=verified(REGION)["audit"]
    dd=box(ref["delta_inner"])
    demand(DLO.lo<dd.lo and (dd-CENTER).mag()<RAD.lo,"longitudinal interval")
    zone=a.station(a.tb,a.db)
    center=a.station(a.t,a.d)
    h=box(ref["Tc_D"])
    coeff=zone.val(d=2)/2+zone.val(t=1,d=1)*h+zone.val(t=2)*h*h/2
    # Compare with the true M_c using the mean secant (Tc-T*)/(d-d*).
    offset=a.d-CENTER
    diff=center.alpha-cost(a.d)
    drift=center.val(d=1)-LIN-2*QUAD*offset
    err=diff+drift*pm(dd-a.d)+(coeff-QUAD)*I(0,((dd-a.d)*(dd-a.d)).hi)
    demand(err.lo>NEAR.hi and err.hi<scaled("1.25e-11"),"cost floor")
    demand(K.hi<cost(dd).lo and (MARGIN:=1-ONE/(8*K*HOT)).lo>0
           and 16*K.lo*K.lo*HI.lo>S**3,"outer anchor")
    domain=box(ref["T"])
    demand(domain.lo<LOW.lo<a.t.lo<a.t.hi<HIGH.lo<domain.hi,"time nesting")
    demand(box(ref["M_edge_gap_lower"]).lo>err.hi,"edge gap")
    return dict(inner=dd.pair(),parameter=domain.pair(),quadratic=coeff.pair(),
                gap=err.pair(),hot_margin=MARGIN.pair(),turn_gap=box(ref["M_edge_gap_lower"]).pair())


class ColdBound(Cold):
    def __init__(self):
        self.d,self.g,self.k=DLO,GHI,K
        self.z="band"
        self.left,self.right = Ring(4),Ring(5)
        self.weight=(self.d-self.left.d)/(self.right.d-self.left.d)
        demand(0<self.weight.lo<self.weight.hi+1<=S,"interpolation")


def budget():
    domain=CENTER+pm(RAD)
    # A degree-15 Delta interpolant on each real beta ordinate.
    # Radius 1000. Majorize it on the same kernel bound used for beta.
    limit=pt(".35")
    r=1000*RAD
    extra=CENTER+pm(r)
    demand(extra.lo>0 and
           (CORE+I(LIN.mag())*r+QUAD*r*r+UNDER).hi<limit.lo,"complex cost")
    centre,width=axes(3)
    b=centre-width
    u=centre+width
    demand(cos_lower(2*u*r/((b*I(extra.lo)).exp()-1)).lo>0 and
           cos_lower(u*r).lo>0,"complex Delta discriminant")
    info,first=alias(3,domain,limit)
    extra_bound=4*box(info["majorant"])*1000/(1000**ND*999)
    total=I(first)+2*N*extra_bound
    info.update(delta_radius=r.pair(),delta_error=extra_bound.pair(),total=total.pair())
    return info,total.hi


def coefficients(folder,index):
    i,d=point(index)
    b,r=axes(i)
    node=json.loads(gzip.decompress(path(folder,index).read_bytes()))
    demand(node["hashes"]==sources() and node["base"]==BASE and node["index"]==index
           and node["centre"]==b.pair() and node["half"]==r.pair() and node["nodes"]==N
           and node["degree"]==40 and node["delta"]==d.pair()
           and (node["seed"],node["J"],node["omega"])==(None,"-0.2","1"),"inputs")
    m=K if index<8 else cost(d)
    return transform([pencils(v,b+r*y,m,"normal")
                      for v,y in zip(node["values"],roots(N),strict=True)])


def stored(col):
    v=derivative(col)
    return (col,v,I(sum(x.mag() for x in derivative(v))))


class Anchor(Panel):
    def __init__(self,folder,i):
        self.i=i
        self.b,self.r=axes(i)
        self.a,self.c=self.b.lo-self.r.lo,self.b.lo+self.r.lo
        self.budget,self.err=alias(i,DLO,K)
        self.data=[stored(v) for v in zip(*coefficients(folder,i))]

class Surface(Panel):
    def __init__(self,folder):
        self.i=3
        self.b,self.r=axes(3)
        self.a,self.c=self.b.lo-self.r.lo,self.b.lo+self.r.lo
        self.budget,self.err=budget()
        print("assembling two-variable coefficients",flush=True)
        flat=transform([[y for v in coefficients(folder,i) for y in v]
                        for i in range(8,8+ND)])
        self.data=[]
        for j in range(163):
            terms=[v[j::163] for v in flat]
            demand(len(terms[0])==N,"two-dimensional shape")
            self.data.append(([stored(a) for a in terms[:3]],
                              I(sum(c.mag() for row in terms[3:] for c in row))))

    def test(self,beta,x,y):
        r=(beta-self.b)/self.r
        demand(self.a<=beta.lo<=beta.hi<=self.c,"surface range")
        t=I(max(-S,r.lo),min(S,r.hi))
        c=mid(t)
        h=pm(t-c)
        h2=I(0,(h*h/2).hi)
        v=[ONE,c]
        for _ in range(2,N):
            v.append(2*c*v[-1]-v[-2])
        vals=[]
        for cols,rem in self.data:
            a,b,f=[dot(v,e)+dot(v,u)*h+pm(q*h2) for e,u,q in cols]
            vals.append((a+pm(rem),b,f))
        def verify(interval,depth):
            z=2*interval*interval-1
            z=I(max(-S,z.lo),min(S,z.hi))
            out=[]
            for k in range(0,163,41):
                co=[a+b*interval+f*z for a,b,f in vals[k:k+41]]
                co[0]-=I(self.err)
                try:
                    out.append(positive(co,x,y,38))
                except ArithmeticError:
                    if depth>=10 or h.hi>scaled(".0003")//(1<<depth):
                        return
                    c=mid(interval)
                    left=verify(I(interval.lo,c.lo),depth+1)
                    if not left: return
                    right=verify(I(c.hi,interval.hi),depth+1)
                    if not right: return
                    return [r+s for r,s in zip(left,right)]
            return [*out,1]
        return verify(I(-S,S),0)


def warm(folder):
    zones=[(pt(a),pt(b),pt(x)) for a,b,x in SEAMS]
    zones.extend(((pt(".17"),OUT0,HI),(OUT1,HOT,HI)))
    parts=[[] for _ in zones]
    panels=[]
    for i in range(8):
        p=Anchor(folder,i)
        n=0
        for rows,(l,h,x) in zip(parts,zones):
            a,b=max(p.a,h.inv().lo),min(p.c,l.inv().hi)
            if a>=b: continue
            added=p.cover(a,b,ZERO,x)
            rows.extend(added)
            n+=len(added)
        panels.append(dict(i=i,range=I(p.a,p.c).pair(),budget=p.budget))
        print(i,n,flush=True)
    p=Surface(folder)
    panels.append(dict(i="surface",budget=p.budget))
    for l,h in ((OUT0,LOW),(HIGH,OUT1)):
        zones.append((l,h,HI))
        rows=p.cover(h.inv().lo,l.inv().hi,ZERO,HI)
        parts.append(rows)
        print("surface",len(rows),flush=True)
    proof=[]
    for rows,(l,h,x) in zip(parts,zones):
        demand(box(rows[0]["beta"]).lo<=h.inv().lo and box(rows[-1]["beta"]).hi>=l.inv().hi
               and all(v["beta"][1]==u["beta"][0] for v,u in zip(rows,rows[1:])),
               "panel gap")
        proof.append(dict(T=I(l.lo,h.hi).pair(),xmax=x.pair(),blocks=rows))
    return dict(stages=proof,panels=panels)


def run(folder):
    chk=quadratic()
    ring=ColdBound().run()
    pilots=warm(folder)
    deps=[REGION,FOLD,CHART,trace_path(4),trace_path(5),*(path(folder,i) for i in range(8+ND))]
    return dict(**provenance(SOURCES,deps),passed=True,cold=ring,warm=pilots,local=chk,
        d_lower=DLO.pair(),g_upper=GHI.pair(),outside=[LOW.pair(),HIGH.pair()],price_gap=NEAR.pair(),
        scope="No competing fields outside the temperature box for |Delta-Delta*|<=5e-6 "
              "and m>=M(Tc(Delta),Delta)-9e-12.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    if a.output.exists(): raise FileExistsError(a.output)
    write(a.output,run(a.input.resolve()))
