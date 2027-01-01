"""Temperature interpolation and implicit derivatives on the cold arcs."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial

from ft_tc_enclosure import I, S, ONE, ZERO, fmt, scaled
from ft_tc_low_chart import CENTER, WIDTH, N, FIELDS
from ft_tc_open_trace import demand
from ft_tc_pair_trace import trace
from ft_tc_rectangle import derivative
from ft_tc_scale_field import box, point, power, pm, dot, weights
from ft_tc_scale_series import root, mid, intersect
from ft_tc_upper_bounds import enclose, tail

RADIUS = point(".16")
LOG = point(".512")
HC = point(".243")
TEMP = box([".1",".14"])


def contour(b,h):
    """Normalized path kernel dominated by real beta=b and field h."""
    w,v = (-b*point(".6")).exp(),(-b*point(".4")).exp()
    den = (b*point(".8")).exp()
    z0,z1,z2 = [trace(b,point(".4"),x,y) for x,y in ((ZERO,ZERO),(h,ZERO),(h,h))]
    off = (z1-z0)/den
    diag = ((z2-2*z1+z0)/den).sqrt()
    gap = (point(".4")-v-w)*(point(".6")-diag)-off
    small = point(".0005")
    zero = small*(1-small-v)-w*w
    demand(min(z.lo for z in (gap,off,zero))>0 and diag.hi<scaled(".6")
           and (LOG.exp()*point(".6")*(1-small)).lo>S,"spectral gap "+fmt(b.lo))
    return dict(b=fmt(b.lo),h=fmt(h.hi),gap=fmt(gap.lo),zero=fmt(zero.lo))


@lru_cache(None)
def bounds():
    # Bernstein ellipse rho=2, plus a chain of beta discs.
    demand(N==128 and (CENTER-5*WIDTH/4).lo>scaled("6.75") and
           (CENTER+5*WIDTH/4).hi<scaled("10.4") and 104*17<67*28,"ellipse")
    ell = contour(point("6.75"),point(".28"))
    knots = [scaled("7.14")+i*scaled(".13") for i in range(23)]
    demand(knots[0]<=TEMP.inv().lo and knots[-1]>=TEMP.inv().hi,"coverage")
    disks = []
    for l,r in zip(knots,knots[1:]):
        b = I(l)-RADIUS
        h = I(((I(r)+RADIUS)*HC/b).hi)
        disks.append(contour(b,h))
    errs = []
    for k in range(1,7):
        bound = F(".512")/(F("6.75")*F(".17")**(2*k))
        errs.append([enclose(tail(N,F(2),bound,r)*F(7,10)**r) for r in range(4)])
    return ell,disks,errs


def rem(x,j):
    """Absolute derivatives of x^6/(r^6*(r-x))."""
    r = HC*HC
    u = I(x.hi)
    demand(0<=x.lo<=x.hi<r.lo,"field")
    return sum((comb(j,i)*factorial(6)//factorial(6-i)*factorial(j-i)
                *power(u,6-i)/power(r-u,1+j-i) for i in range(j+1)),ZERO)/power(r,6)


class Section:
    def __init__(self,t,values):
        self.t = t
        self.a = values
        b = t.inv()
        self.radius = [LOG*v for v in (t,1+b/RADIUS,2*power(b,3)/power(RADIUS,2),
            6*power(b,5)/power(RADIUS,3)+6*power(b,4)/power(RADIUS,2))]

    def val(self,x,j=0,r=0):
        demand(0<=j<=3 and 0<=r<=3,"derivative")
        y = ZERO
        for i in range(5,j-1,-1):
            y = x*y-self.a[i][r]*(factorial(i)//factorial(i-j))
        return y+pm(self.radius[r]*rem(x,j))

    def gain(self,x):
        # R(T,x) - R(T,0)
        y = ZERO
        for i in range(5,0,-1):
            y = x*y-self.a[i][0]
        return x*y+pm(self.radius[0]*rem(x,0))


class Chart:
    def __init__(self,data,label,cut):
        label = fmt(point(label).lo)
        demand(label[1:] in FIELDS and data["N"]==N and data["order"]==6 and
               data["degree"]==300,"settings")
        row, = [z for z in data["rows"] if z["delta"]==label]
        self.label = label
        self.d = point(label)
        self.cut = cut
        self.poly = []
        self.err = bounds()[2]
        for line in row["curves"]:
            y = [box(v) for v in line]
            demand(len(y)==N,"shape")
            coeff = [y]
            for _ in range(3):
                coeff.append(derivative(coeff[-1]))
            self.poly.append(coeff)
        demand(len(self.poly)==6,"orders")

    def at(self,t):
        return self._at(t.lo,t.hi)

    @lru_cache(maxsize=384)
    def _at(self,l,h):
        t = I(l,h)
        demand(TEMP.lo<=l<=h<=TEMP.hi,"temperatures")
        b = t.inv()
        y = (b-CENTER)/WIDTH
        w = weights(intersect(y,I(-S,S)))
        vals = []
        for poly,error in zip(self.poly,self.err,strict=True):
            a,g,u,v = [dot(row,w)/power(WIDTH,j)+pm(error[j]) for j,row in enumerate(poly)]
            vals.append([a,-g*b*b,u*power(b,4)+2*g*power(b,3),
                         -v*power(b,6)-6*u*power(b,5)-6*g*power(b,4)])
        if l!=h:
            # Mean-value tightening, conditional on fixed longitudinal field.
            center = self.at(mid(t)).a
            for p,c in zip(vals,center,strict=True):
                for j in (2,1,0):
                    p[j] = intersect(p[j],c[j]+(t-mid(t))*p[j+1])
        return Section(t,vals)

    def arc(self,t):
        """Conditional on F<=0. Existence of the arc is checked separately."""
        s = self.at(t)
        u = I(0,self.cut.hi)
        v = s.val
        demand(s.a[1][0].lo<=0 and v(u,2).hi<0 and v(self.cut,1).hi<0,"arc")
        x = root(u,lambda y:v(y,1),lambda y:v(y,2))
        m = -s.a[0][0]+s.gain(mid(x))+v(x,1)*(x-mid(x))
        m1 = v(x,0,1)
        a,b = v(x,2),v(x,1,1)
        dx = -b/a
        d2 = -(v(x,1,2)+2*v(x,2,1)*dx+v(x,3)*dx*dx)/a
        m2 = v(x,0,2)+b*dx
        m3 = v(x,0,3)+3*v(x,1,2)*dx+3*v(x,2,1)*dx*dx+v(x,3)*power(dx,3)
        demand(m1.lo>0,"slope")
        return dict(T=t,g=1/(4*m.sqrt()),x=x,P=x*m,Q=t*x*m1,M=m,Mt=m1,
            Rxx=a,Rxt=b,St=(m1+t*m2)/m-t*m1*m1/(m*m),
            Pt=dx*m+x*m1,Ptt=d2*m+2*dx*m1+x*m2,
            Qt=x*m1+t*(dx*m1+x*m2),Qtt=2*(dx*m1+x*m2)+t*(d2*m1+2*dx*m2+x*m3))
