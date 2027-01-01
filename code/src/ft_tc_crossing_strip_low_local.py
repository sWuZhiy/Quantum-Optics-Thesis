"""Continuous d in [.398,.3985]. Same coefficient family, rechecked contours."""
from ft_tc_crossing_strip_local import (Family, Strip, CODE, I, S, ONE, ZERO, D0, STEP,
    CUT, MAX_X, START, FINISH, RAD, power, derivative, compressed, horner,
    scaled, fmt, point, box, demand)
from ft_tc_crossing_strip_shift import DeltaSlope
from ft_tc_crossing_strip_fold_local import error_factor
from ft_tc_strong_chart import BANDS, RADIUS, isolate

LOW = box([".398",".3985"])
SOURCES = (*CODE,"crossing_strip_shift","crossing_strip_fold_local","crossing_strip_low_local")


def real_disks():
    return [isolate(6+ONE*i/2-RADIUS,6+ONE*(i+1)/2+RADIUS,h*ONE/1000,I(LOW.lo))
            for i,h in enumerate(BANDS)]


def build(s,family,d,differentiated):
    s.d,s.cut,s.order = d,CUT,9
    s.u = u = (d-D0)/STEP
    demand(-2*S<=u.lo<=u.hi<=-S,"low strip")
    s.lines = []
    for nodes,poly,err in family.table:
        n = len(nodes)
        amplification = ONE*2**(n-1)
        if differentiated:
            poly = [[v*j/STEP for v in p] for j,p in enumerate(poly) if j]
            amplification *= (n-1)/STEP
        if len(poly)>3:
            poly = [*poly[:2],[horner(z,u) for z in zip(*poly[2:])]]
        series = []
        for line in poly:
            coeff = [line]
            for _ in range(3):
                coeff.append(derivative(coeff[-1]))
            series.append([compressed(v) for v in coeff])
        error = [e*amplification for e in err]
        s.lines.append((list(zip(*series)),error,error_factor(nodes,u,differentiated)))


class LowStrip(Strip):
    def __init__(self,family,d):
        build(self,family,d,False)


class LowSlope(DeltaSlope):
    def __init__(self,family,d):
        build(self,family,d,True)
