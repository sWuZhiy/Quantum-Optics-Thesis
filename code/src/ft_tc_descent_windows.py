"""Shared two-temperature protocol from three independent pressure charts."""
import argparse
from pathlib import Path
from ft_tc_descent_field import (optical_slope,Family,Section,evaluate,FIELD,BASE,box,verified,scaled,pt,
        SET,provenance,write,fmt,contiguous,demand)
import ft_tc_return_field as prior
import ft_tc_excess_across as upper

PARENT = BASE.parent
T1,T2=box([".1199",".1201"]),box([".1499",".1501"])
CODE=tuple(dict.fromkeys((*SET,*prior.SET,*upper.NAMES,"descent_windows")))


def measure(data,source,cutoff):
    def value(d,t):
        m=pt(".12" if t.hi<scaled(".13") else ".15")
        if source=="series":
            c=upper.Lower(data,d) if d.hi<=upper.SPAN.hi else upper.Surface(data,d)
            p,dp=upper.bound(c,m)[0],upper.bound(c,t)[1]
        else:
            make,solve=(prior.Section,prior.evaluate) if source=="prior" else (Section,evaluate)
            c=make(data,d)
            s=c.on(t)
            p=solve(c.on(m))["P"]
            dp=optical_slope(s,solve(s))
        return p+dp*(t-m)
    rows=[]
    a=verified(cutoff)
    demand(a["passed"],"ancestor")
    for i,row in enumerate(a["rows"]):
        d,p=box(row["delta"]),box(row["P0"])
        r=value(d,T1)-p
        s=value(d,T2)-p
        demand(r.lo>0>s.hi,"unresolved "+str((d.pair(),r.pair(),s.pair())))
        rows.append(dict(delta=d.pair(),early=r.pair(),late=s.pair()))
        if i%80==0:print(source,i,flush=True)
    return rows


def run():
    f=Family()
    g=prior.Family()
    h=upper.Anchored()
    sources=[FIELD/"witness.json",prior.FIELD/"witness.json",upper.BASE/"near/across.json"]
    files=[*sources,*f.files,*g.files,*h.files]
    info=provenance(CODE,files)
    rows=[]
    for a,b,c in zip((h,g,f),("series","prior","new"),sources[::-1],strict=True):
        rows.extend(measure(a,b,c))
    rows.sort(key=lambda x:scaled(x["delta"][0]))
    contiguous(rows,"delta",scaled(".38"),scaled(".398"))
    demand(info==provenance(CODE,files),"source drift")
    return dict(**info,passed=True,early=T1.pair(),late=T2.pair(),rows=rows,
                positive=fmt(min(box(a["early"]).lo for a in rows)),
                negative=fmt(max(box(a["late"]).hi for a in rows)),
                scope="Requires each source's separate global field check and the new cover.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
