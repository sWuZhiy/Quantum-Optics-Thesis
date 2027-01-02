"""Continuous lower-field low-T comparison down to inverse temperature 16."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from ft_tc_excess_lower import (Anchored, Lower, SPAN, I, S, CODE, ONE, XMAX,
    CUT, RAD, CENTER, WIDTH, STEP, SOURCE, ROOT, D0, derivative, demand, pair, dot, power,
    pm, scaled, point, box, fmt, mid, horner, isolate, provenance, write, verified, root,
    weights, Local, contiguous, intersect)

BASE = ROOT/"results/runs/2027-01-02-ft-tc-excess"
COOL = box([".0625",".105"])
R = point(".07")
H = (442,434,428,421,415,409,404,398,393,388,384,379,375)
HD = (397,391,386,381,376,371,366,362,357,353,349,345,341)


def disks():
    rows = []
    for i,(x,y) in enumerate(zip(H,HD,strict=True)):
        b = ONE*(19+i)/2-R
        c = ONE*(20+i)/2+R
        low = I((I(SPAN.lo)-c*RAD/b).lo)
        rows.append(dict(real=isolate(b,c,x*ONE/1000,I(SPAN.lo)),
                         complex=isolate(b,c,y*ONE/1000,low)))
    demand(COOL.inv().lo>=19*S//2 and COOL.inv().hi<=(19+len(H))*S//2,"grid")
    return rows


class Cool(Lower):
    @lru_cache(maxsize=512)
    def _at(self,l,h):
        demand(COOL.lo<=l<=h<=COOL.hi,"T")
        t = I(l,h)
        b = t.inv()
        w = weights((b-CENTER)/WIDTH)[:48]
        ix = min(len(H)-1,(2*b.hi-19*S)//S)
        s = Local(t,[])
        s.h = ONE*H[ix]/1000
        s.radius = [2*t,2*(1+b/R),4*power(b,3)/power(R,2)]
        hd = ONE*HD[ix]/1000
        for k,(groups,err,factor) in enumerate(self.lines,1):
            a,g,u = [horner([dot(line,w) for line in group],self.u)/power(WIDTH,j)+pm(err[j])
                     for j,group in enumerate(groups)]
            v = [a,-g*b*b,u*power(b,4)+2*g*power(b,3)]
            s.a.append([y+pm(e*factor/power(hd,2*k)) for y,e in zip(v,s.radius)])
        if l!=h:
            for row,z in zip(s.a,self.at(mid(t)).a,strict=True):
                for j in (1,0):
                    row[j] = intersect(row[j],z[j]+(t-mid(t))*row[j+1])
        return s


def verify(c,t,a,b):
    s = c.at(t)
    v = s.val(I(0,CUT.hi),2)
    f = s.a[1][0]
    demand(f.hi<0 and v.hi<0,"curvature")
    x = root(I(0,CUT.hi),lambda y:s.val(y,1),lambda y:s.val(y,2))
    y = mid(x)
    p = x*s.val(x)
    q = x*t*s.val(x,0,1)
    demand(p.hi<a.lo and q.hi<b.lo,"peak")
    gap = s.gain(y)
    edges = [CUT.lo,*[i*S//1000 for i in (15,17,20,22,24,26,28,29,30)]]
    def segment(l,r,depth=0):
        w = I(l,r)
        slope = s.val(w,1).hi
        if slope<0:
            return [(l,r,"slope",slope)]
        diff = (s.gain(w)-gap).hi
        if diff<0:
            return [(l,r,"gap",diff)]
        demand(depth<6,"tail")
        m = (l+r)//2
        return segment(l,m,depth+1)+segment(m,r,depth+1)
    rows = [z for l,r in zip(edges,edges[1:]) for z in segment(l,r)]
    parts = {k:fmt(max(z[3] for z in rows if z[2]==k)) for k in ("slope","gap")
             if any(z[2]==k for z in rows)}
    return dict(**pair(dict(T=t,x=x,F=f,P=p,Q=q,Rxx=v)),checks=len(rows),caps=parts)


def run():
    f = Anchored()
    bounds = disks()
    file = BASE/"near/lower.json"
    stage = verified(file)
    demand(stage["passed"] and stage["delta"]==SPAN.pair() and
           stage["T"][0]==COOL.pair()[1],"match")
    rows = []
    for i,v in enumerate(stage["rows"]):
        c = Cool(f,box(v["delta"]))
        def visit(l,r,depth=0):
            try:
                return [verify(c,I(l,r),box(v["P"]["P"]),box(v["Q"]["Q"]))]
            except ArithmeticError:
                if depth>=12:
                    print(i,fmt(l),fmt(r),flush=True)
                    raise
            m = (l+r)//2
            return visit(l,m,depth+1)+visit(m,r,depth+1)
        parts = visit(COOL.lo,COOL.hi)
        contiguous(parts,"T",COOL.lo,COOL.hi)
        rows.append(dict(delta=v["delta"],cells=parts))
        print(i,len(parts),flush=True)
    contiguous(rows,"delta",SPAN.lo,SPAN.hi)
    return dict(**provenance((*CODE,"excess_lower","excess_cool"),[*f.files,file]),
                passed=True,disks=bounds,T=COOL.pair(),delta=SPAN.pair(),x_max=fmt(XMAX.lo),
                rows=rows,scope="Near-field cold continuation only.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
