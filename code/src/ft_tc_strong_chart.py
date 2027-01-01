"""A rank-one path kernel plus a positive overlap remainder.

Uniform complex domain for beta and h. The modulus of each complex path
weight is majorized by a real path measure. Spectral isolation uses only
the trace of a four-state matrix with three values of the contact energy.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, comb

from ft_tc_enclosure import I, S, ZERO, ONE, scaled, fmt
from ft_tc_low_surface import Chart
from ft_tc_open_trace import demand
from ft_tc_pair_trace import multiply
from ft_tc_rectangle import derivative
from ft_tc_scale_field import power, point, box, weights, dot, pm
from ft_tc_scale_series import intersect, mid
from ft_tc_strong_moments import CENTER, WIDTH, FIELDS, CODE, N
from ft_tc_upper_bounds import enclose, tail

MODULES = (*CODE,"strong_chart","low_surface","pair_trace","scale_series","upper_bounds")
BANDS = (446,444,441,436,431,426,420,415,410,405,400,395,390,385,381,377,
         372,368,365,361,357,354)
RADIUS = point(".4")
ELLIPSE_H = point(".065")
DOMAIN = box([".059",".166"])
CUT = {"0.3985":".006","0.3995":".00325"}


def contact(beta,a,h,j):
    """Trace for energy a(n1+n2)-j n1 n2 with both transverse fields h."""
    diag = [ZERO,a,a,2*a-j]
    eye = [[ONE if i==k else ZERO for k in range(4)] for i in range(4)]
    mat = [[beta*[-diag[i],h/2,h/2,ZERO][i^k]/128
            for k in range(4)] for i in range(4)]
    demand(max(sum(x.mag() for x in row) for row in mat)<=S//2 and
           2*S<(1<<45)*factorial(45),"contact series")
    y = eye
    for k in range(44,0,-1):
        z = multiply(mat,y)
        y = [[eye[i][j]+z[i][j]/k for j in range(4)] for i in range(4)]
    y = [[v+I(-1,1) for v in row] for row in y]
    for _ in range(7):
        y = multiply(y,y)
    return sum(y[i][i] for i in range(4))


def isolate(b,c,h,d):
    """Re beta>=b, |beta|<=c, |h_complex|<=h. Quantities here are real."""
    a = d+point(".8")
    demand(b.lo>0 and c.lo>=b.hi and a.lo>h.hi>0,"complex domain")
    ratio = c/b
    v = [contact(b,a,h*ratio,j*point(".8")) for j in range(3)]
    rr = ratio*(v[2]-2*v[1]+v[0]).sqrt()
    ray = ratio*(v[1]-v[0])
    eps = a-(a*a-h*h).sqrt()
    small = (-a*b+c*eps).exp()
    lower = (-c*eps/2).exp()*(1-small)
    disc = point(".2")
    margin = disc*(lower-disc-rr)-ray
    demand(margin.lo>0 and rr.lo>0 and ray.lo>0 and 2*lower.lo>S and
           small.hi<=scaled(".01") and (c*eps/2).hi<=scaled(".72") and
           (point(".52").exp()*point(".6")).lo>S and
           (point(".011").exp()*point(".99")).lo>S,"rank-one contour "+fmt(b.lo))
    # |log(lambda(h)/lambda(0))| <= .72+2*(.011+.52) < 2.
    return dict(b=fmt(b.lo),c=fmt(c.hi),h=fmt(h.lo),norm=fmt(rr.hi),
                contraction=fmt(ray.hi),free=fmt(lower.lo),margin=fmt(margin.lo))


@lru_cache(None)
def certificates(label):
    d = point(label)
    demand(label in FIELDS and len(BANDS)==22 and CENTER.lo-5*WIDTH.hi//4==scaled("4.625")
           and CENTER.hi+5*WIDTH.hi//4==scaled("18.375"),"ellipse")
    ell = isolate(point("4.625"),point("18.375"),ELLIPSE_H,d)
    disks = [isolate(6+ONE*i/2-RADIUS,6+ONE*(i+1)/2+RADIUS,h*ONE/1000,d)
             for i,h in enumerate(BANDS)]
    return dict(ellipse=ell,disks=disks)


def remainder(n,x,j,h):
    r,u = h*h,I(x.hi)
    demand(0<=x.lo<=x.hi<r.lo and 0<=j<=3,"Cauchy range")
    return sum((comb(j,i)*(factorial(n)//factorial(n-i))*factorial(j-i)
                *power(u,n-i)/power(r-u,1+j-i) for i in range(j+1)),ZERO)/power(r,n)


class Local:
    def __init__(self,t,y):
        self.a,self.t = y,t
        beta = t.inv()
        k = max(0,(2*beta.hi-12*S)//S)
        demand(k<len(BANDS) and beta.lo>=6*S,"disk index")
        self.h = BANDS[k]*ONE/1000
        self.radius = [2*v for v in (t,1+beta/RADIUS,2*power(beta,3)/power(RADIUS,2),
            6*power(beta,5)/power(RADIUS,3)+6*power(beta,4)/power(RADIUS,2))]

    def val(self,x,j=0,r=0):
        demand(0<=r<=3 and 0<=j<=3,"derivative")
        k = len(self.a)
        y = ZERO
        for i in range(k-1,j-1,-1):
            y = x*y-self.a[i][r]*(factorial(i)//factorial(i-j))
        return y+pm(self.radius[r]*remainder(k,x,j,self.h))

    def gain(self,x):
        y = ZERO
        for a in reversed(self.a[1:]):
            y = x*y-a[0]
        return x*y+pm(self.radius[0]*remainder(len(self.a),x,0,self.h))


class Strong(Chart):
    """Interval-valued R and derivatives on one fixed-delta section."""
    def __init__(self,data,label="0.3985"):
        row, = [w for w in data["rows"] if w["delta"]==label]
        self.label = label
        self.d = point(label)
        self.cut = point(CUT[label])
        self.order = data["order"]
        demand(data["passed"] and self.order in (8,9,10) and len(row["curves"])==self.order
               and data["N"]==N==128 and data["center"]==CENTER.pair()
               and data["width"]==WIDTH.pair(),"interpolation setup")
        self.proof = certificates(label)
        self.err,self.poly = [],[]
        for k,line in enumerate(row["curves"],1):
            demand(len(line)==N,"shape")
            m = F(2)/(F("4.625")*F(".065")**(2*k))
            self.err.append([enclose(tail(N,F(2),m,j)*F(2,11)**j) for j in range(4)])
            coeff = [[box(y) for y in line]]
            for _ in range(3):
                coeff.append(derivative(coeff[-1]))
            self.poly.append(coeff)

    @lru_cache(maxsize=1536)
    def _at(self,l,h):
        t = I(l,h)
        demand(DOMAIN.lo<=l<=h<=DOMAIN.hi,"temperature")
        b = t.inv()
        w = weights((b-CENTER)/WIDTH)
        vals = []
        for poly,error in zip(self.poly,self.err,strict=True):
            a,g,u,v = [dot(row,w)/power(WIDTH,j)+pm(error[j]) for j,row in enumerate(poly)]
            vals.append([a,-g*b*b,u*power(b,4)+2*g*power(b,3),
                         -v*power(b,6)-6*u*power(b,5)-6*g*power(b,4)])
        if l!=h:
            for row,z in zip(vals,self.at(mid(t)).a,strict=True):
                for j in (2,1,0):
                    row[j] = intersect(row[j],z[j]+(t-mid(t))*row[j+1])
        return Local(t,vals)
