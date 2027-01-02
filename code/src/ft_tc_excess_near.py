"""Uniform coexistence arcs below d=.398. Ninth-order anchor at the seam."""
from fractions import Fraction as F
from ft_tc_crossing_strip_joint import (MODULES, station, partials, at_joint, S_delta,
    demand, box, point, I, S, fmt, scaled, mid, root, pair, provenance, verified, write)
from ft_tc_crossing_strip_local import (Family, Strip, matrix, dot, power, pm, RAD,
    derivative, horner, compressed, ONE, ZERO, STEP, D0, START, FINISH, MAX_X,
    N, ELLIPSE_H, enclose, tail, ROOT, H_D)
from ft_tc_crossing_strip_fold_local import error_factor
from ft_tc_crossing_strip_shift import DeltaSlope
from ft_tc_strong_chart import BANDS, RADIUS, isolate

SOURCE = ROOT/"results/runs/2027-01-02-ft-tc-crossing/strip"
CODE = tuple(dict.fromkeys((*MODULES, "excess_near")))
BAND = box([".3975",".398"])


class Anchored(Family):
    """Add a direct anchor to the high orders."""
    def __init__(self):
        super().__init__(SOURCE)
        self.files.append(SOURCE/"low-direct.json")
        direct = verified(self.files[-1])
        demand(direct["passed"] and direct["delta"]=="0.398" and
               direct["N"]==N and direct["order"]==9, "direct coefficients")
        for k in range(6,10):
            old,poly,_ = self.table[k-1]
            nodes = (-2, *old)
            values = [[box(v) for v in direct["curves"][k-1]]]
            for j in old:
                values.append([horner(row,j*ONE) for row in zip(*poly)])
            mat = matrix(nodes)
            coeff = [[dot(line,col) for col in zip(*values)] for line in mat]
            factor = I(sum(v.mag() for line in mat for v in line))
            major = F(2)/(F("4.625")*F(ELLIPSE_H.lo,S)**(2*k))
            err = [factor*enclose(tail(N,F(2),major,j)*F(2,11)**j) for j in range(4)]
            self.table[k-1] = (nodes,coeff,err)
        self.disks = [isolate(6+ONE*i/2-RADIUS,6+ONE*(i+1)/2+RADIUS,h*ONE/1000,I(BAND.lo))
                      for i,h in enumerate(BANDS)]

        self.series = []
        for nodes,poly,err in self.table:
            terms = []
            for line in poly:
                c = [line]
                for _ in range(3):
                    c.append(derivative(c[-1]))
                terms.append([compressed(v) for v in c])
            self.series.append((nodes,list(zip(*terms)),err))


def build(s,family,d,diff):
    s.d,s.order = d,9
    s.u = u = (d-D0)/STEP
    demand(-3*S<=u.lo<=u.hi<=-2*S,"d")
    s.cut = point(".006") if d.lo>=scaled(".39795") else point(".0072")
    s.lines = []
    for nodes,series,err in family.series:
        n = len(nodes)
        mult = 3**(n-1)*ONE
        if diff:
            mult *= (n-1)/STEP
        groups = []
        for group in series:
            cs = ([[v*j/STEP for v in line] for j,line in enumerate(group) if j]
                  if diff else group)
            if len(cs)>3:
                cs = [*cs[:2],[horner(z,u) for z in zip(*cs[2:])]]
            groups.append(cs)
        s.lines.append((groups,[e*mult for e in err],error_factor(nodes,u,diff)))


class Surface(Strip):
    def __init__(self,family,d):
        build(self,family,d,False)


class Slope(DeltaSlope):
    def __init__(self,family,d):
        build(self,family,d,True)


def arclocations(family,d):
    chart,grad = Surface(family,d),Slope(family,d)
    delta = I(BAND.hi)-mid(d)
    p = station(chart,grad,"P",point(".124926")-point(".30")*delta+pm(point(".000065")))
    q = station(chart,grad,"Q",point(".147518")+delta*(point("4.26")-delta*780)
                +pm(point(".00025")))
    ratio = q["Q"]/p["P"]
    j = at_joint(chart,grad,I(p["T"].hi,q["T"].lo),ratio)
    sd = (q["Q_d"]-ratio*p["P_d"])/p["P"]
    jt = (sd-S_delta(j))/j["St"]
    jp = j["P_d"]+j["Pt"]*jt
    dt = q["T"]-p["T"]
    demand(dt.lo>0 and j["Pt"].hi<0<j["Qt"].lo,"joint order")
    return dict(T_P=p["T"],T_Q=q["T"],P_max=p["P"],Q_max=q["Q"],dT=dt,
                T_j=j["T"],g_j=j["g"],P_j=j["P"],Q_j=j["Q"],
                T_P_d=p["dT"],T_Q_d=q["dT"],T_j_d=jt,P_j_d=jp,
                ratio=j["P"]/p["P"],P_max_d=p["P_d"],Q_max_d=q["Q_d"])
