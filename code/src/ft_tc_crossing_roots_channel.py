"""Interior of the continuous reentrant window, including three thermal markers."""
import argparse
import gzip
import json
from fractions import Fraction as Fr
from math import factorial
from pathlib import Path

from ft_tc_crossing_roots_channelnodes import (HERE,GRID,CODE,N,K,D0,STEP,MID,HALF,
        INDEX,KREF,G,ORDER,data_file)
from ft_tc_crossing_roots_schur import (I,S,ONE,ZERO,pt,mid,power,dyn,fmt,scaled,
        power_eval,enclose,cos_lower,dot,demand)
from ft_tc_crossing_roots_continuous import GBAND,T,D,X
from ft_tc_crossing_roots_warm import Panel
from ft_tc_crossing_roots_fold import (lebesgue,newton_coeff,combine,split,ALL_Z,
        write,verified,box,derivative,hull_intersect)
from ft_tc_global_report import ROOT,sha
from ft_tc_scale_field import provenance

FIELD=I(0,scaled(".0012"))
W=I(-scaled(".000020"),scaled(".000001"))
TABLE=HERE/"table.json.gz"


def budget(tight=False):
    demand(N==16 and K==11 and ORDER==7 and GRID==(0,1,2,4),"degree")
    r=32
    hb=pt(".4")
    radius=HALF*enclose((Fr(r)+Fr(1,r))/2)
    demand(radius.hi<hb.lo,"beta ellipse")
    dx=pt(".01")
    x=pt(".00085" if tight else ".0024")
    w=pt(".10")
    b,c=MID-HALF-hb,MID+HALF+hb
    rd=b*D0-c*dx
    p=hb*D0+c*dx
    demand(rd.lo>0 and cos_lower(2*p/(rd.exp()-1)).lo>0 and
           cos_lower(p+pt(".8")*hb).lo>0,"normalization")
    cost=c*KREF+w
    l=(cost*x).exp()
    q=2*dyn(c,x)*l
    a=2*l/(1-q)
    m=2*(1+a)*(1+a)
    late=4*(1+a)*a*power(q,8)
    far=pt(".08")
    v=(cost*far).exp()
    f=2*dyn(c,far)*v
    u=sum(2*v*power(f,i) for i in range(8))
    high=2*(1+u)*(1+u)*power(x/far,K+1)
    rho=dx/(dx-4*STEP)*power(4*STEP/(dx-4*STEP),4)
    demand(q.hi<S and x.hi<far.lo and w.lo>W.mag(),"radius")
    leb=lebesgue()
    base=(rho*m+leb*(late+high))/x
    gaps=(hb,x-(pt(".00065") if tight else I(FIELD.hi)),w-I(W.mag()))
    def error(j,i,k):
        alias=enclose(Fr(4*N**(2*j),r**N)/(1-Fr(N+1,N)**(2*j)/r))
        v=base*factorial(j)/power(hb,j)+leb*(m/x)*alias/power(HALF,j)
        return v*factorial(i)*factorial(k)/power(gaps[1],i)/power(gaps[2],k)
    return {(j,i,k):I(-error(j,i,k).hi,error(j,i,k).hi)
            for j in range(3) for i in range(3) for k in range(4) if i+j+k<=3}


def weights(b):
    u=(b-MID)/HALF
    demand(u.mag()<S,"temperature domain")
    y=mid(u)
    r=(u-y).mag()
    p=[ONE,y]
    for _ in range(2,N):
        p.append(2*y*p[-1]-p[-2])
    return [I(max(-S,z.lo-k*k*r),min(S,z.hi+k*k*r)) for k,z in enumerate(p)]


def read():
    doc=json.loads(gzip.decompress(TABLE.read_bytes()))
    files=[ROOT/"code"/"src"/f"ft_tc_{s}.py" for s in CODE]+[data_file(z) for z in GRID]
    demand(doc["hashes"]=={p.relative_to(ROOT).as_posix():sha(p) for p in files} and
           (doc["K"],doc["N"],doc["grid"])==(K,N,list(GRID)),"channel metadata")
    tables=[list(zip(*[[I(*v) for v in row] for row in node])) for node in doc["rows"]]
    result=[]
    for j in range(len(INDEX)):
        coeff=[newton_coeff(v) for v in zip(*(table[j] for table in tables))]
        result.append([(u,derivative(u),derivative(derivative(u))) for u in zip(*coeff)])
    return result


class Channel:
    def __init__(self,table,z=ALL_Z):
        self.z=z
        self.err=budget()
        self.table=table
        self.tight=budget(True)

    def panel(self,b):
        w=weights(b)
        return [[combine([dot(w,col[j]) for col in term],self.z)/power(HALF,j)
                 for term in self.table] for j in range(3)]

    def jets(self,table,x,w=W):
        demand(FIELD.lo<=x.lo<=x.hi<=FIELD.hi and W.lo<=w.lo<=w.hi<=W.hi,"channel domain")
        def evaluate(j,i,k):
            terms=[]
            for (a,c),v in zip(INDEX,table[j]):
                if a<i or c<k:
                    continue
                while len(terms)<=a-i:
                    terms.append([])
                terms[-1].append(v*(factorial(a)//factorial(a-i))*(factorial(c)//factorial(c-k)))
            # Preserve all missing lower x powers when the w derivative removes them.
            values=[power_eval(t,w) for t in terms]
            err=self.tight if x.hi<=scaled('.00065') else self.err
            return power_eval(values,x)+err[j,i,k]
        f=evaluate
        v=f(0,0,1)
        demand(v.hi<0,"simple root")
        a=-f(1,0,0)/v
        u=-f(0,1,0)/v
        vv=f(0,0,2)
        av=f(1,0,1)
        uv=f(0,1,1)
        aa=-(f(2,0,0)+2*av*a+vv*a*a)/v
        au=-(f(1,1,0)+av*u+uv*a+vv*a*u)/v
        uu=-(f(0,2,0)+2*uv*u+vv*u*u)/v
        d=(f(2,1,0)+u*f(2,0,1)+2*a*(f(1,1,1)+u*f(1,0,2))+
           a*a*(f(0,1,2)+u*f(0,0,3)))
        aau=-(d+2*(av+vv*a)*au+(uv+vv*u)*aa)/v
        return dict(F=f(0,0,0),Fw=v,wb=a,wx=u,wbb=aa,wxb=au,wxx=uu,wbbx=aau,
                    Fx=f(0,1,0),Fww=vv,Fwx=uv,Fxx=f(0,2,0))

    def limits(self,b):
        row=self.jets(self.panel(b),FIELD)
        a=row["wx"]
        p=row["wxx"]
        q=row["wxb"]
        d=row["wbb"]
        risk=I(FIELD.hi)
        bound=I((q-a/b).mag())
        c=2*a+risk*p
        margin=d-risk*bound*bound/c if c.lo>0 else -ONE
        test=d+FIELD*row["wbbx"]
        return {**row,"curvature":margin,"peak":test}

    def cover(self,b,depth=0):
        row=self.limits(b)
        if (min(row[k].lo for k in ("wx","wxx","curvature","peak"))>0 and
                row["wxb"].hi<0):
            return [dict(beta=b.pair(),**{k:v.pair() for k,v in row.items()})]
        demand(depth<12,"unresolved channel "+str(b.pair()))
        return [r for c in split(b) for r in self.cover(c,depth+1)]

def point(job,t):
    demand(job.z.lo==job.z.hi==0,"Delta")
    b=t.inv()
    row=job.panel(b)
    x,w=FIELD,W
    for _ in range(10):
        parts=job.jets(row,x,w)
        a=parts["Fw"]
        c=parts["Fx"]
        h=a+w*parts["Fww"]-x*parts["Fwx"]
        l=w*parts["Fwx"]-c-x*parts["Fxx"]
        det=a*l-c*h
        demand(det.lo>0,"spectral inverse")
        center=job.jets(row,mid(x),mid(w))
        f=center["F"]
        g=mid(w)*center["Fw"]-mid(x)*center["Fx"]
        w=hull_intersect(w,mid(w)-(l*f-c*g)/det)
        x=hull_intersect(x,mid(x)-(a*g-h*f)/det)
    j=job.jets(row,x,w)
    return dict(T=t.pair(),x=x.pair(),P=(KREF*x).pair(),w=w.pair(),
                d=(j["wb"]+x*j["wxb"]).pair(),energy=j["wb"].pair(),
                entropy=(b*j["wb"]-w).pair())


def centres(job):
    result=[]
    for key,lo,hi in (("d",".217724080",".217724145"),
                      ("energy",".217795060",".217795103"),
                      ("entropy",".217795246",".217795290")):
        rows=[point(job,pt(v)) for v in (lo,hi)]
        demand(box(rows[0][key]).lo>0 and box(rows[1][key]).hi<0,"interior bracket "+key)
        result.append(dict(key=key,T=I(scaled(lo),scaled(hi)).pair(),guards=rows))
    return result


def run():
    source=HERE.parent/"amplitude.json"
    e=box(verified(source)["second"]["epsilon"])
    b=T.inv()
    dk=I((1/(16*GBAND*GBAND)-KREF).mag())
    demand((b*dk).hi<=W.hi and (b*dk+e/(X*(1-e))).hi<=-W.lo,"spectral range")
    demand((D0+ALL_Z*STEP).pair()==D.pair() and T.lo>0,"delta range")
    panel=Panel(3,5)
    outer=panel.cover(b.lo,b.hi,FIELD.hi,scaled(".56"))
    table=read()
    cells=Channel(table).cover(b)
    marks=centres(Channel(table,ZERO))
    code=(*CODE,"crossing_roots_channel","crossing_roots_fold","upper_join","upper_bounds",
          "crossing_roots_amplitude","crossing_roots","scaleup_field_fold")
    files=[TABLE,source,HERE.parent/"warm"/"3"/"warm5.json.gz"]
    return dict(**provenance(code,files),passed=True,outer=outer,cells=cells,
                temperature=T.pair(),g=GBAND.pair(),delta=D.pair(),field=FIELD.pair(),
                w=W.pair(),centres=marks,
                scope="One maximum of ordered P and two distinct interior zeros of energy "
                      "and entropy differences. The thermal brackets only apply at the centre.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
