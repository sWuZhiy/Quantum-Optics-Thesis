"""Outward three-moment check on all remaining real-temperature windows."""
import argparse
from fractions import Fraction as Fr
import gzip
import json
from pathlib import Path

from ft_tc_crossing_roots_cold import (CENTRES,HALFWIDTH,HI,SEAMS,params,certify_polynomial)
from ft_tc_crossing_roots_nodes import BASE,CODE,N,axes,roots,sources
from ft_tc_crossing_roots_schur import INPUT,cheb
from ft_tc_enclosure import I,S,ONE,ZERO,scaled,fmt
from ft_tc_global import exponential,P
from ft_tc_global_report import write
from ft_tc_rectangle import transform
from ft_tc_scale_field import dot,provenance
from ft_tc_scaleup_field_fold import pt,demand
from ft_tc_upper_bounds import cos_lower,enclose

WARM=INPUT.parent/"warm"
Q=pt("2.65")
C=pt("1.75")
CENTRAL={4:(".2067",".2097"),5:(".21732",".2185")}


def panel_path(i,z):
    return WARM/str(i)/f"warm{z}.json.gz"


def alias(i,d,k):
    mid,half=axes(i)
    R=(6,6,10,14,6,10,8,9)[i]
    radius=half*enclose((Fr(R)+Fr(1,R))/2)
    b,c=mid-radius,mid+radius
    p=radius*d/((b*d).exp()-1)
    h=radius*(d+pt(".8"))
    demand(b.lo>0 and cos_lower(2*p).lo>0 and cos_lower(h).lo>0,"lambda0 branch")
    x=pt(".6")
    y=c*x.sqrt()/2
    m=(y.exp()+(-y).exp())/2-1
    b2,v=16*m,4*m
    l=(c*k*x).exp()
    theta=C*x
    w=2*Q*l+Q*Q*x+v*v/x
    a=(l+theta)*(l+theta)*(l+4)+(l+2*theta)*b2+v*b2
    e=b2*(v+theta)*(v+theta)
    bound=(w+l)*a+(1+2*Q)*e
    major=2*bound*bound/(x*x)
    err=major*enclose(Fr(4,R**N)/(1-Fr(1,R)))
    demand(max(w.hi,(l+theta).hi,2*bound.hi)<major.lo and HI.hi<x.lo,"ellipse")
    return dict(R=R,radius=radius.pair(),majorant=major.pair(),alias=err.pair()),err.hi


def pencils(vec,b,k,mode):
    demand(len(vec)==13*41,"input")
    p=[P([I(*z) for z in vec[j:j+41]]) for j in range(0,len(vec),41)]
    x=P([ZERO,ONE]+[ZERO]*39)
    l=exponential(b*k,40)
    theta=x*C
    w=2*Q*l-x*(Q*Q)-p[-1]
    r=l-theta
    def entry(j):
        a,u,e,f=p[j:12:3]
        c=r*r*((l if j!=1 else 0)-a)-(l-2*theta)*u-e
        tail=f-2*theta*e+theta*theta*u
        return l*c-tail if mode=="ordered" else w*c-tail*(2*Q)
    aa,ab,bb=map(entry,(0,1,2))
    det=(aa*bb-ab*ab).exact_zeros(1)
    return w.t+r.t+(aa+bb).t+det.t[1:]


class Panel:
    def __init__(self,i,z,mode="normal"):
        self.i,self.z,self.mode=i,z,mode
        mid,half=axes(i)
        self.mid,self.half=mid,half
        self.a,self.b=mid.lo-half.lo,mid.hi+half.hi
        d,g,k=params(z)
        small=CENTRES[z]-HALFWIDTH
        if mode=="ordered":
            k=1/(16*small*small)
        if mode=="conditioned":
            k=I(k.lo,(1/(16*small*small)).hi)
        self.budget,self.err=alias(i,d,k)
        data=json.loads(gzip.decompress(panel_path(i,z).read_bytes()))
        demand((data["index"],data["base"],data["seed"],data["J"],data["omega"],
                data["delta"],data["centre"],data["half"],data["degree"],data["nodes"],
                data["hashes"])==(i,BASE,None,"-0.2","1",d.pair(),mid.pair(),half.pair(),
                                    40,N,sources()),"node metadata")
        vals=[pencils(v,mid+half*x,k,mode)
              for v,x in zip(data["values"],roots(N),strict=True)]
        table=transform(vals)
        self.cols=list(zip(*table))

    def bounds(self,beta):
        demand(self.a<=beta.lo<=beta.hi<=self.b,"panel")
        weights=cheb((beta-self.mid)/self.half)
        row=[dot(weights,col) for col in self.cols]
        if self.mode=="ordered":
            return [[-v for v in row[123:]]]
        return [row[:41],row[41:82],row[82:123],row[123+int(self.mode=="conditioned"):]]

    def test(self,beta,x0,x1):
        info=[]
        for poly in self.bounds(beta):
            p=[poly[0]-I(self.err),*poly[1:]]
            q,n=certify_polynomial(p,x0,x1,-10)
            if not n:
                return None
            info.append([fmt(q),n])
        return info

    def cover(self,a,b,x0,x1,level=0):
        beta=I(a,b)
        low,high=x0,x1
        if self.mode=="ordered":
            trial=5*(pt(".21047")-I((a+b)//2).inv())
            demand(0<trial.lo<=trial.hi<HI.lo,"ordered trial")
            low=trial.lo
            high=trial.hi
        info=self.test(beta,low,high)
        if info:
            return [dict(beta=beta.pair(),x=I(low,high).pair(),positive=info)]
        demand(level<22,"no coverage "+str((self.z,self.i,self.mode,beta.pair(),
                                          I(x0,x1).pair())))
        m=(a+b)//2
        return self.cover(a,m,x0,x1,level+1)+self.cover(m,b,x0,x1,level+1)

    def run(self):
        rows=[]
        for label,lo,hi,xa,xb in domains(self.z,self.mode):
            u,v=pt(hi).inv().lo,pt(lo).inv().hi
            a,b=max(self.a,u),min(self.b,v)
            if a>=b:
                continue
            x0,x1=scaled(xa),scaled(xb)
            cells=self.cover(a,b,x0,x1)
            demand(scaled(cells[0]["beta"][0])==a and scaled(cells[-1]["beta"][1])==b and
                   all(l["beta"][1]==r["beta"][0] for l,r in zip(cells,cells[1:])),
                   "beta partition")
            rows.append(dict(label=label,beta=I(a,b).pair(),cells=cells))
        return dict(z=self.z,index=self.i,mode=self.mode,budget=self.budget,rows=rows)


def domains(z,mode):
    a,b=CENTRAL[z]
    if mode=="conditioned":
        demand(z==5,"continuous window")
        return [("both_roots",a,b,"0",".56")]
    if mode=="ordered":
        demand(z==4,"ordered window")
        return [("middle",".2071",".20954","0",".56")]
    demand(mode=="normal","mode")
    vals=[("normal_warm",".17",a,"0",".56"),("normal_hot",b,".4","0",".56")]
    vals.extend((f"seam_{j}",t0,t1,"0",x) for j,(t0,t1,x) in enumerate(SEAMS))
    if z==4:
        vals.extend([("normal_before",a,".2068","0",".56"),
                     ("normal_after",".20956",b,"0",".56")])
        for key,lo,hi,x0,x1 in (("entry",".2068",".2071",".014",".020"),
                                ("exit",".20954",".20956",".004",".0052")):
            vals.extend([(key+"_small",lo,hi,"0",x0),(key+"_large",lo,hi,x1,".56")])
    return vals


def run():
    rows=[]
    for z,mode in ((4,"normal"),(4,"ordered"),(5,"normal"),(5,"conditioned")):
        for i in (range(8) if mode=="normal" else [3]):
            p=Panel(i,z,mode)
            r=p.run()
            print(z,i,mode,sum(len(a["cells"]) for a in r["rows"]),flush=True)
            rows.append(r)
        for label,a,b,_,_ in domains(z,mode):
            pairs=[c["beta"] for r in rows if (r["z"],r["mode"])==(z,mode)
                   for c in r["rows"] if c["label"]==label]
            demand(scaled(pairs[0][0])<=pt(b).inv().lo and scaled(pairs[-1][1])>=pt(a).inv().hi
                   and all(u[1]==v[0] for u,v in zip(pairs,pairs[1:])),"incomplete panel union")
    files=[panel_path(i,z) for i in range(8) for z in (4,5)]
    sources=(*CODE,"crossing_roots_cold","crossing_roots_schur","crossing_roots_warm",
             "rectangle","scale_field","upper_bounds","global_report","scaleup_field_fold")
    return dict(**provenance(sources,files),passed=True,rows=rows)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
