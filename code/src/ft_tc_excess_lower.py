"""Locate every photon and heat maximizer on a continuous lower-field temperature window."""
import argparse
from functools import lru_cache
from pathlib import Path

from ft_tc_excess_near import (Anchored, Strip, derivative, CODE, BAND, SOURCE, ROOT,
    I, ONE, ZERO, S, scaled, fmt, point, box, pm, power, demand, mid, root, pair,
    provenance, write, verified, isolate, D0, STEP, H_D, RAD, RADIUS, horner, dot)
from ft_tc_rectangle import contiguous
from ft_tc_scale_series import intersect
from ft_tc_scale_field import weights
from ft_tc_strong_chart import Local, CENTER, WIDTH

SPAN = box([".395",".3975"])
TEMP = box([".105",".166"])
SPLIT = point(".14")
XMAX = point(".03")
CUT = point(".0142")
H = [point(str(x))/1000 for x in (503,500,494,488,480,470,465,460,455,450,
                                    445,440,435,430,425,420,415,410)]
SMALL_R = point(".12")


def certify():
    records = []
    for i,h in enumerate(H):
        a = 6+ONE*i/5
        b,c = a-SMALL_R,a+ONE/5+SMALL_R
        low = I((I(SPAN.lo)-c*RAD/b).lo)
        records.append(dict(real=isolate(b,c,h,I(SPAN.lo)),
                            complex=isolate(b,c,point(".375"),low)))
    demand(6*S<=TEMP.inv().lo<=TEMP.inv().hi<=(6+len(H)*ONE/5).lo,"domain")
    return records


class Lower(Strip):
    """Value and first T derivative of R; second T derivative used for centering."""
    def __init__(self,family,d):
        self.d,self.cut,self.order = d,CUT,9
        self.u = u = (d-D0)/STEP
        demand(-8*S<=u.lo<=u.hi<=-3*S,"lower extension")
        self.lines = []
        for nodes,series,err in family.series:
            a = ONE
            for i in nodes:
                a *= u-i
            factor = I(a.mag())*power(STEP/RAD,len(nodes))
            groups = []
            for cs in series[:3]:
                if len(cs)>3:
                    cs = [*cs[:2],[horner(z,u) for z in zip(*cs[2:])]]
                groups.append(cs)
            self.lines.append((groups,[e*8**(len(nodes)-1) for e in err],factor))

    @lru_cache(maxsize=512)
    def _at(self,l,h):
        t = I(l,h)
        demand(TEMP.lo<=l<=h<=TEMP.hi,"temperature")
        b = t.inv()
        w = weights((b-CENTER)/WIDTH)[:48]
        s = Local(t,[])
        s.h = H[(b.hi-6*S)*5//S]
        s.radius = [2*t,2*(1+b/SMALL_R),4*power(b,3)/power(SMALL_R,2)]
        hd = point(".375")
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


def check_station(c,t):
    s = c.at(t)
    u = I(0,CUT.hi)
    edges = [CUT.lo,scaled(".015"),scaled(".017"),scaled(".021"),
             scaled(".025"),scaled(".028"),XMAX.hi]
    residual = max(s.val(I(a,b),1).hi for a,b in zip(edges,edges[1:]))
    v = s.val(u,2)
    demand(v.hi<0 and residual<0,"concavity or tail "+str((fmt(v.hi),fmt(residual))))
    f = s.a[1][0]
    if f.lo>=0:
        x = ZERO
    else:
        x = root(u,lambda b:s.val(b,1),lambda b:s.val(b,2))
        if f.hi>=0:
            x = I(0,x.hi)
    p = x*s.val(x)
    q = x*t*s.val(x,0,1)
    if f.hi>=0:
        p,q = I(0,p.hi),I(min(0,q.lo),max(0,q.hi))
    return dict(T=t,F=f,Rxx=v,rx_cap=I(residual),x=x,P=p,Q=q)


def sector(family,d):
    c = Lower(family,d)
    a,b = (check_station(c,point(u)) for u in (".125",".15"))
    demand(a["P"].lo>0 and b["Q"].lo>0,"positive anchors")
    def visit(l,r,depth=0):
        try:
            z = check_station(c,I(l,r))
            if l>=SPLIT.lo or l==TEMP.lo:
                demand(z["P"].hi<a["P"].lo,"photon")
            if r<=SPLIT.lo or r==TEMP.hi:
                demand(z["Q"].hi<b["Q"].lo,"heat")
            return [z]
        except ArithmeticError as err:
            if depth>=11:
                raise ArithmeticError(str((d.pair(),fmt(l),fmt(r),str(err)))) from err
            m = (l+r)//2
            return visit(l,m,depth+1)+visit(m,r,depth+1)
    cells = visit(TEMP.lo,SPLIT.lo)+visit(SPLIT.lo,TEMP.hi)
    p = min(a["P"].lo-v["P"].hi for v in cells if v["T"].lo>=SPLIT.lo or v["T"].lo==TEMP.lo)
    q = min(b["Q"].lo-v["Q"].hi for v in cells if v["T"].hi<=SPLIT.hi or v["T"].hi==TEMP.hi)
    l = max(v["T"].hi for v in cells if v["P"].hi>=a["P"].lo)
    r = min(v["T"].lo for v in cells if v["Q"].hi>=b["Q"].lo)
    return dict(delta=d.pair(),P=pair(a),Q=pair(b),P_margin=fmt(p),Q_margin=fmt(q),
                P_before=fmt(l),Q_after=fmt(r),cells=[pair(v) for v in cells])


def run():
    f = Anchored()
    bounds = certify()
    rows = []
    for i in range(40):
        l = SPAN.lo+(SPAN.hi-SPAN.lo)*i//40
        r = SPAN.lo+(SPAN.hi-SPAN.lo)*(i+1)//40
        entry = sector(f,I(l,r))
        rows.append(entry)
        contiguous(entry["cells"],"T",TEMP.lo,TEMP.hi)
        print(i,fmt(l),len(entry["cells"]),flush=True)
    contiguous(rows,"delta",SPAN.lo,SPAN.hi)
    return dict(**provenance((*CODE,"excess_lower"),f.files),passed=True,
                delta=SPAN.pair(),T=TEMP.pair(),split=fmt(SPLIT.lo),
                x_max=fmt(XMAX.lo),cut=fmt(CUT.lo),disks=bounds,rows=rows,
                scope="All maximizers in this temperature window, on the stated x range. "
                      "Requires a separate large-field bound. No uniqueness claim.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
