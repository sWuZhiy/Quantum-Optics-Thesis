"""Controlled T in [.09,.14] on one lower longitudinal-field slice."""
from fractions import Fraction as F
from functools import lru_cache

from ft_tc_deep_moments import D, N, DEPTH, ORDER, CENTER, WIDTH, SOURCE
from ft_tc_enclosure import I, S, fmt, scaled
from ft_tc_low_refine import Extended
from ft_tc_low_surface import Chart, LOG, HC, RADIUS, contour
from ft_tc_open_trace import demand
from ft_tc_rectangle import derivative
from ft_tc_scale_field import box, point, power, pm, dot, weights
from ft_tc_scale_series import mid, intersect
from ft_tc_upper_bounds import enclose, tail

DOMAIN = box([".09",".14"])
MODULES = (*SOURCE,"deep_chart","low_surface","low_refine","low_peaks","scale_series",
           "pair_trace","sextic_box","upper_join")


@lru_cache(None)
def certificates():
    demand((CENTER-5*WIDTH/4).lo>scaled("6.6") and
           (CENTER+5*WIDTH/4).hi<scaled("11.7") and 117*15<66*27,
           "analytic ellipse")
    ell = contour(point("6.6"),point(".27"))
    # Cover real inverse temperatures plus complex disks at all their points.
    knots = [scaled("7.14")+i*scaled(".13") for i in range(32)]
    demand(knots[0]<=DOMAIN.inv().lo and knots[-1]>=DOMAIN.inv().hi,"domain")
    disks = []
    for l,r in zip(knots,knots[1:]):
        b = I(l)-RADIUS
        h = I(((I(r)+RADIUS)*HC/b).hi)
        disks.append(contour(b,h))
    errors = []
    for k in range(1,ORDER+1):
        m = F(".512")/(F("6.6")*F(".15")**(2*k))
        errors.append([enclose(tail(N,F(2),m,j)*F(63,125)**j) for j in range(4)])
    return ell,disks,errors


class Deep(Chart):
    """Derivative enclosures on the entire cold part of this slice."""
    def __init__(self,data,cut):
        demand(data["degree"]==DEPTH and data["order"]==ORDER and data["N"]==N
               and data["center"]==CENTER.pair() and data["half_width"]==WIDTH.pair(),"chart")
        row, = data["rows"]
        self.d = D
        self.label = fmt(D.lo)
        demand(row["delta"]==self.label and len(row["curves"])==ORDER,"slice")
        self.cut = cut
        self.err = certificates()[2]
        self.poly = []
        for line in row["curves"]:
            y = [box(v) for v in line]
            demand(len(y)==N,"interpolation order")
            coeff = [y]
            for _ in range(3):
                coeff.append(derivative(coeff[-1]))
            self.poly.append(coeff)

    @lru_cache(maxsize=384)
    def _at(self,l,h):
        t = I(l,h)
        demand(DOMAIN.lo<=l<=h<=DOMAIN.hi,"temperature outside chart")
        b = t.inv()
        w = weights(intersect((b-CENTER)/WIDTH,I(-S,S)))
        vals = []
        for poly,error in zip(self.poly,self.err,strict=True):
            a,g,u,v = [dot(row,w)/power(WIDTH,j)+pm(error[j]) for j,row in enumerate(poly)]
            vals.append([a,-g*b*b,u*power(b,4)+2*g*power(b,3),
                         -v*power(b,6)-6*u*power(b,5)-6*g*power(b,4)])
        if l!=h:
            c = mid(t)
            for row,z in zip(vals,self.at(c).a,strict=True):
                for j in (2,1,0):
                    row[j] = intersect(row[j],z[j]+(t-c)*row[j+1])
        return Extended(t,vals)
