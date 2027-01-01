"""Interpolate nine infinite-chain field coefficients on .3985 <= Delta <= .3995."""
from fractions import Fraction as F
from functools import lru_cache
from math import prod

from ft_tc_crossing_strip_nodes import MODULES, K, LABELS
from ft_tc_enclosure import I, S, ZERO, ONE, scaled, fmt
from ft_tc_global_report import ROOT
from ft_tc_open_trace import demand
from ft_tc_rectangle import derivative
from ft_tc_scale_field import point, box, pm, dot, weights, power
from ft_tc_scale_series import mid, intersect
from ft_tc_strong_chart import (Strong, Local, CENTER, WIDTH, ELLIPSE_H, N, BANDS,
                                 RADIUS, isolate, certificates, MODULES as SOURCES)
from ft_tc_upper_bounds import enclose, tail
from ft_tc_upper_join import verified

CODE = tuple(dict.fromkeys((*MODULES,*SOURCES,"crossing_strip_local","crossing_strip_center")))
BASE = ROOT/"results"/"runs"/"2027-01-01-ft-tc-strong"
D0 = point(".399")
STEP = point(".0005")
DOMAIN = D0+pm(STEP)
RAD = point(".1")
FLOOR = point(".3975")
START, FINISH = point(".06"), point(".166")
CUT = point(".006")
MAX_X = point(".016")
H_D = [min(365,y-45)*ONE/1000 for y in BANDS]


@lru_cache(None)
def proof():
    demand((CENTER-WIDTH).lo<=FINISH.inv().lo<=START.inv().hi<=(CENTER+WIDTH).hi,
           "inverse-temperature domain")
    demand(DOMAIN.pair()==["0.3985","0.3995"] and (D0-3*STEP).lo>=FLOOR.hi,"field domain")
    # Complex displacement Delta -> Delta+z. Re(beta*(a+z)) >= b*a-c*|z|.
    rows = []
    for i,h in enumerate(H_D):
        b,c = 6+i*ONE/2-RADIUS,6+(i+1)*ONE/2+RADIUS
        low = I((FLOOR-c*RAD/b).lo)
        rows.append(dict(**isolate(b,c,h,low),d_eff=fmt(low.lo)))
    ell = isolate(point("4.625"),point("18.375"),ELLIPSE_H,FLOOR)
    return dict(anchors=ell,real=certificates("0.3985")["disks"],
                complex=rows,Delta_radius=fmt(RAD.lo),beta_radius=fmt(RADIUS.lo))


@lru_cache(None)
def matrix(nodes):
    """Power coefficients of cardinal polynomials in u=(Delta-.399)/.0005."""
    cols = []
    for j in nodes:
        y = [F(1)]
        for i in nodes:
            if i!=j:
                y = [(a-i*b)/(j-i) for a,b in zip([F(0)]+y,y+[F(0)])]
        cols.append([enclose(q) for q in y])
    return list(zip(*cols))


def horner(rows,u):
    y = rows[-1]
    for a in reversed(rows[:-1]):
        y = a+u*y
    return y


def compressed(line,terms=48):
    v = sum(w.mag() for w in line[terms:])
    return [line[0]+I(-v,v),*line[1:terms]]


class Family:
    """Tensor polynomial, with interpolation errors added separately by coordinate."""
    def __init__(self,folder):
        self.files = [folder/"nodes.json", BASE/"moments9.json",folder/"center.json"]
        extra,old,center = map(verified,self.files)
        rows = {}
        for k,obj in ((K,extra),(9,old)):
            demand(obj["order"]==k and obj["passed"] and obj["center"]==CENTER.pair()
                   and obj["width"]==WIDTH.pair() and obj["N"]==N==128,"geometry")
            for row in obj["rows"]:
                index = (point(row["delta"])-D0)/STEP
                j,rem = divmod(index.lo,S)
                demand(not rem and index.hi==index.lo and j not in rows,"grid")
                demand(len(row["curves"])==k and all(len(c)==N for c in row["curves"]),
                       "coefficient count")
                rows[j] = [[box(v) for v in line] for line in row["curves"]]
        demand(center["passed"] and center["delta"]=="0.399" and center["N"]==N and
               len(center["curves"])==center["order"]==6,"higher center order")
        all_center = [[box(v) for v in line] for line in center["curves"]]
        for p,q in zip(rows[0],all_center[:K],strict=True):
            demand(all(not (a-b).sign() for a,b in zip(p,q,strict=True)),"center replay")
        rows[0].append(all_center[-1])
        self.proof = proof()
        self.table = []
        for k in range(1,10):
            nodes = tuple(range(-3,4)) if k<=K else ((-1,0,1) if k==6 else (-1,1))
            mat = matrix(nodes)
            poly = [[dot(line,col) for col in zip(*(rows[j][k-1] for j in nodes))]
                    for line in mat]
            # |u|<=1. This bounds the sum of cardinal magnitudes, not only one of them.
            factor = I(sum(v.mag() for line in mat for v in line))
            major = F(2)/(F("4.625")*F(ELLIPSE_H.lo,S)**(2*k))
            err = [factor*enclose(tail(N,F(2),major,j)*F(2,11)**j) for j in range(4)]
            self.table.append((nodes,poly,err))


class Strip(Strong):
    """Same derivative and maximization interface as a single section."""
    def __init__(self,family,d):
        self.d,self.cut,self.order = d,CUT,9
        u = (d-D0)/STEP
        demand(u.mag()<=S,"longitudinal strip")
        self.lines = []
        self.u = u
        for k,(nodes,poly,err) in enumerate(family.table,1):
            series = []
            groups = [*poly[:2],[horner(z,u) for z in zip(*poly[2:])]] if k<=K else poly
            for y in groups:
                coeff = [y]
                for _ in range(3):
                    coeff.append(derivative(coeff[-1]))
                series.append([compressed(v) for v in coeff])
            u2 = I(0,u.mag()) if not u.sign() else I(min(abs(u.lo),abs(u.hi)),u.mag())
            product = prod((u2*u2-i*i) for i in range(1,4))*u if k<=K else u2*u2-1
            if k==6:
                product = product*u
            factor = I(product.mag())*power(STEP/RAD,len(nodes))
            self.lines.append((list(zip(*series)),err,factor))

    @lru_cache(maxsize=1024)
    def _at(self,l,h):
        demand(START.lo<=l<=h<=FINISH.hi,"temperature")
        t = I(l,h)
        beta = t.inv()
        s = Local(t,[])
        w = weights((beta-CENTER)/WIDTH)[:48]
        ix = max(0,(2*beta.hi-12*S)//S)
        r = H_D[ix]*H_D[ix]
        for k,(poly,err,factor) in enumerate(self.lines,1):
            a,g,u,v = [horner([dot(v,w) for v in group],self.u)/power(WIDTH,j)+pm(err[j])
                       for j,group in enumerate(poly)]
            raw = [a,-g*beta*beta,u*power(beta,4)+2*g*power(beta,3),
                   -v*power(beta,6)-6*u*power(beta,5)-6*g*power(beta,4)]
            s.a.append([z+pm(rad*factor/power(r,k)) for z,rad in zip(raw,s.radius)])
        if l!=h:
            for row,z in zip(s.a,self.at(mid(t)).a,strict=True):
                for j in (2,1,0):
                    row[j] = intersect(row[j],z[j]+(t-mid(t))*row[j+1])
        return s
