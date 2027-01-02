"""Continue the near-field peak comparison beyond the inverse temperature grid."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

from ft_tc_excess_lower import (Anchored, Lower, SPAN, I, S, CODE, ONE, ZERO, XMAX, SMALL_R,
    CUT, RAD, CENTER, WIDTH, STEP, SOURCE, ROOT, D0, derivative, demand, pair, dot, power,
    pm, scaled, point, box, fmt, mid, horner, isolate, provenance, write, verified,
    check_station, Local, contiguous)
from ft_tc_crossing_strip_local import matrix, tail, enclose
from ft_tc_enclosure import quartic_box
from ft_tc_scale_series import intersect

BASE = ROOT/"results/runs/2027-01-02-ft-tc-excess"
WARM = box([".166",".175"])
from ft_tc_crossing_strip_nodes import table, LABELS, roots, weights
from ft_tc_crossing_strip_low_direct import load as direct_load
from ft_tc_crossing_strip_center import powers
from ft_tc_strong_moments import load, DEPTH, _known
from ft_tc_crossing_strip_local import BASE as ARCHIVE

CENTER,WIDTH,N = point("5.875"),point(".175"),32
RHO = F(4)
H,HD = point(".49"),point(".375")
NAMES = (*CODE,"excess_lower","excess_warm","crossing_strip_low_direct",
         "crossing_strip_low_trace")


def constraints():
    b,c = I(WARM.inv().lo)-SMALL_R,I(WARM.inv().hi)+SMALL_R
    low = I((I(SPAN.lo)-c*RAD/b).lo)
    demand(((WARM.inv()-CENTER)/WIDTH).mag()<S,"sampling domain")
    f = quartic_box(I(WARM.hi),I(SPAN.lo)).v
    demand(f.lo>0,"after upper tricritical line")
    rad = WIDTH*17/8
    return dict(real=isolate(b,c,H,I(SPAN.lo)),complex=isolate(b,c,HD,low),F=f.pair(),
                ellipse=isolate(CENTER-rad,CENTER+rad,point(".30"),point(".3975")))


def prepare():
    zz = roots(N)
    wm = list(zip(*(weights(z)[:N] for z in zz)))
    files = [SOURCE/"trace"/(n+".json") for n in ("status","trace")]
    direct = direct_load(*files)
    data = {}
    for label in ("0.398","0.3985","0.3995", "0.399", "0.3975","0.4","0.4005"):
        order = 9
        if label=="0.398":
            tables = direct
        elif label in ("0.3985","0.3995"):
            paths = {n:ARCHIVE/"worker"/f"{label[2:]}-{n}"/"trace.json" for n in (10,11)}
            files.extend(paths.values())
            tables = {n:load(p,label,n,9) for n,p in paths.items()}
        elif label=="0.399":
            order = 6
            tables = {n:powers(n) for n in (7,8)}
        else:
            order = 5
            tables = {n:table(n,label) for n in (6,7)}
        items = [spectrum(CENTER+WIDTH*s,point(label),tables,order) for s in zz]
        key = (point(label)-D0)/STEP
        demand(key.lo==key.hi and key.lo%S==0,"anchor")
        data[key.lo//S] = [[dot(a,b)*(1 if i==0 else 2)/N for i,a in enumerate(wm)]
                             for b in zip(*items)]
        print(label,flush=True)
    rows = []
    for k in range(1,10):
        nodes = tuple(sorted(n for n,y in data.items() if len(y)>=k))
        total = I(sum(v.mag()*8**j for j,row in enumerate(matrix(nodes)) for v in row))
        m = F(2)/(F("5.5")*F(".30")**(2*k))
        err = [total*enclose(tail(N,RHO,m,j)/F(".175")**j) for j in range(3)]
        lines = []
        for line in matrix(nodes):
            p = [dot(line,col) for col in zip(*(data[n][k-1] for n in nodes))]
            lines.append([p,derivative(p),derivative(derivative(p))])
        rows.append((nodes,list(zip(*lines)),err))
    return rows,files


def spectrum(beta,d,tables,order):
    demand(5*S<=beta.lo<=beta.hi<=20*S,"beta")
    a,b = [(beta*(point(".2")+q*d/2)).exp() for q in (1,-1)]
    gap = ((a-b)*(a-b)+4*(-2*beta/5).exp()).sqrt()
    lam = (a+b+gap)/2
    rho = (a+b-gap)/(2*lam)
    demand(0<rho.lo<=rho.hi<S,"isolated root")
    y = []
    for n in (order+1,order+2):
        table = tables[n]
        line = table[-1]
        for k in range(DEPTH,0,-1):
            line = [v+beta*w/k for v,w in zip(table[k-1],line,strict=True)]
        norm = power(lam,n)
        values = [(u+I(-1,1))/norm for u in line]
        demand(not (values[0]-1-power(rho,n)).sign(),"classical partition")
        y.append(values)
    p,q,log = [ONE],[rho],[ZERO]
    for k in range(1,order+1):
        l,u = [(v[k]-_known(p,n)-_known(q,n))/n
               for n,v in zip((order+1,order+2),y,strict=True)]
        p.append((u-rho*l)/(1-rho))
        q.append((l-u)/(power(rho,order)*(1-rho)))
        log.append(p[k]-sum((i*log[i]*p[k-i] for i in range(1,k)),ZERO)/k)
    return [-v/beta for v in log[1:]]


class Extend(Lower):
    def __init__(self,source,d):
        self.d = d
        self.u = u = (d-D0)/STEP
        demand(-8*S<=u.lo<=u.hi<=-3*S,"d")
        self.lines = []
        for nodes,series,err in source:
            a = ONE
            for i in nodes:
                a *= u-i
            factor = I(a.mag())*power(STEP/RAD,len(nodes))
            groups = []
            for cs in series:
                if len(cs)>3:
                    cs = [*cs[:2],[horner(z,u) for z in zip(*cs[2:])]]
                groups.append(cs)
            self.lines.append((groups,err,factor))

    @lru_cache(maxsize=1024)
    def _at(self,l,h):
        demand(WARM.lo<=l<=h<=WARM.hi,"T")
        t = I(l,h)
        b = t.inv()
        w = weights((b-CENTER)/WIDTH)[:N]
        # Local.val uses only h, radius and a. Its built-in beta grid starts at 6.
        s = Local.__new__(Local)
        s.t,s.h,s.a = t,H,[]
        s.radius = [2*t,2*(1+b/SMALL_R),4*power(b,3)/power(SMALL_R,2)]
        for k,(groups,err,factor) in enumerate(self.lines,1):
            a,g,u = [horner([dot(line,w) for line in group],self.u)/power(WIDTH,j)+pm(err[j])
                     for j,group in enumerate(groups)]
            vals = [a,-g*b*b,u*power(b,4)+2*g*power(b,3)]
            s.a.append([y+pm(e*factor/power(HD,2*k)) for y,e in zip(vals,s.radius)])
        if l!=h:
            for row,z in zip(s.a,self.at(mid(t)).a,strict=True):
                for j in (1,0):
                    row[j] = intersect(row[j],z[j]+(t-mid(t))*row[j+1])
        return s


def follow(c,a,b,span,depth=0):
    try:
        z = check_station(c,span)
        demand(z["P"].hi<a.lo and z["Q"].hi<b.lo,"larger value at "+str(span.pair()))
        return [pair(z)]
    except ArithmeticError:
        if depth>=12:
            raise
        m = mid(span).lo
        return (follow(c,a,b,I(span.lo,m),depth+1)
               +follow(c,a,b,I(m,span.hi),depth+1))


def run():
    info = constraints()
    file = BASE/"near/lower.json"
    stage = verified(file)
    demand(stage["passed"] and stage["delta"]==SPAN.pair() and
           stage["T"][1]==WARM.pair()[0],"match")
    src,files = prepare()
    rows = []
    for i,v in enumerate(stage["rows"]):
        c = Extend(src,box(v["delta"]))
        part = follow(c,box(v["P"]["P"]),box(v["Q"]["Q"]),WARM)
        contiguous(part,"T",WARM.lo,WARM.hi)
        rows.append(dict(delta=v["delta"],cells=part))
        print(i,len(part),flush=True)
    contiguous(rows,"delta",SPAN.lo,SPAN.hi)
    return dict(**provenance(NAMES,[*files,file]),
                passed=True,disks=info,T=WARM.pair(),delta=SPAN.pair(),x_max=fmt(XMAX.lo),
                rho=str(RHO),rows=rows,scope="Near-field warm extension only.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
