"""Extend the temperature interpolation to 2<=u<=2.2, i.e. the low-field side of the reentrant pocket."""
from functools import lru_cache

from ft_tc_crossing_strip_local import (Family, Strip, DOMAIN, H_D, STEP, RAD, CUT,
                                        D0, I, S, ONE, ZERO, power, point, box, pm,
                                        derivative, compressed, horner, demand)
from ft_tc_crossing_strip_shift import DeltaSlope

UPPER = box([".4",".4001"])


def error_factor(nodes,u,differentiated):
    a,b = ONE,ZERO
    for i in nodes:
        b,a = b*(u-i)+a,a*(u-i)
    if not differentiated:
        return I(a.mag())*power(STEP/RAD,len(nodes))
    gap = RAD-STEP*(3+max(map(abs,nodes)))
    demand(gap.lo>0,"derivative circle")
    return (I(b.mag())+I(a.mag())*STEP/RAD)*power(STEP/gap,len(nodes))/STEP


def build(s,family,d,differentiated):
    s.d,s.cut,s.order = d,CUT,9
    s.u = u = (d-D0)/STEP
    demand(2*S<=u.lo<=u.hi<=11*S//5,"edge strip")
    s.lines = []
    for nodes,poly,err in family.table:
        n = len(nodes)
        amplification = ONE*3**(n-1)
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


class UpperStrip(Strip):
    def __init__(self,family,d):
        build(self,family,d,False)


class UpperSlope(DeltaSlope):
    def __init__(self,family,d):
        build(self,family,d,True)
