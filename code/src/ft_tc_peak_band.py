"""Interval calculus of the first-order arc across longitudinal fields."""
from functools import lru_cache
from fractions import Fraction as F
from math import factorial, comb
from ft_tc_enclosure import I, ONE, ZERO, scaled
from ft_tc_open_trace import demand
from ft_tc_peak_chart import N
from ft_tc_rectangle import derivative
from ft_tc_scale_field import B, W, R, X, T, power, dot, weights, point, pm, box
from ft_tc_scale_series import inside, root
from ft_tc_scale_window import D
from ft_tc_upper_bounds import enclose, tail
from ft_tc_upper_join import verified

CENTER, HALF = point(".40025"), point(".00001")
RHO = point(".005")


def budget():
    # Radius .01 about .40025 for the Lagrange remainder; |T-T0|<=.005.
    tmin,tmax = F(".1196"),F(".131")
    excursion = F(".005")/(tmin*(tmin-F(".005")))
    lo = min(1/tmax-excursion, F(8)-5*F(".37")/3, 1/tmax-F(".4"))
    hi = max(1/tmin+excursion, F(8)+5*F(".37")/3, 1/tmin+F(".4"))
    demand(lo>7 and hi<9 and lo*F(".40025")-hi*F(".01")>F("2.8"),
           "complex domain")
    # Tensor error = exact d interpolation error plus the interpolated
    # beta-node errors. The latter are attached BEFORE d interpolation.
    out = []
    for k in range(1,7):
        m = F(3,5)/(7*F(".0484")**k)
        t = [enclose(tail(N,F(3),m,r)/F(".37")**r) for r in range(4)]
        e = m*F(1000,998)*F(3,999)**9
        d = [[enclose(e*factorial(r)*200**r*100000**s)
              for s in range(2)] for r in range(4)]
        out.append((t,d))
    return out


def newton(values,z):
    # Nodes i/4 for i=-4,...,4. Function and z derivative.
    coeff = [values[0]]
    for k in range(1,9):
        values = [4*(b-a)/k for a,b in zip(values,values[1:])]
        coeff.append(values[0])
    v,g = coeff[-1],ZERO
    for j in range(7,-1,-1):
        u = z-ONE*(j-4)/4
        g,v = g*u+v,v*u+coeff[j]
    return v,g/HALF


def remainder(x, j):
    """Derivative j of the geometric majorant starting at x^6."""
    u = I(x.hi)
    return sum((comb(j,k)*factorial(6)//factorial(6-k)*factorial(j-k)
                *power(u,6-k)/power(R-u,1+j-k) for k in range(j+1)),ZERO)/power(R,6)


class Surface:
    def __init__(self, file):
        doc = verified(file)
        demand(doc["N"]==N==64 and doc["order"]==6 and doc["degree"]==300 and
               len(doc["rows"])==9, "chart")
        self.budgets = budget()
        self.polys = []
        for j,row in enumerate(doc["rows"]):
            demand(scaled(row["delta"]) == CENTER.lo+HALF.lo*(j-4)//4
                   and len(row["curves"])==6, "d node")
            vals = []
            for curve in row["curves"]:
                p = [box(z) for z in curve]
                demand(len(p)==N, "series size")
                ders = [p]
                for _ in range(3):
                    ders.append(derivative(ders[-1]))
                vals.append(ders)
            self.polys.append(vals)

    def section(self,t,d):
        demand(inside(t,T) and inside(d,D), "section")
        beta = t.inv()
        w = weights((beta-B)/W)[:N]
        values = []
        for k,(_,ed) in enumerate(self.budgets):
            p = []
            for j in range(4):
                # First interpolate each beta coefficient in d. This preserves
                # cancellations in the mixed derivative for non-point t.
                v,g,e,f = self.at_d(k,j,d.lo,d.hi)
                p.append((dot(v,w)/power(W,j)+e,dot(g,w)/power(W,j)+f))
            a = {}
            for s in range(2):
                u,y,h,b = [v[s] for v in p]
                for r,q in enumerate((u,-y*power(beta,2),
                      h*power(beta,4)+2*y*power(beta,3),
                      -b*power(beta,6)-6*h*power(beta,5)-6*y*power(beta,4))):
                    a[r,s] = q+pm(ed[r][s])
            values.append(a)
        return Section(t,values)

    @lru_cache(maxsize=480)
    def at_d(self,k,j,l,r):
        z = (I(l,r)-CENTER)/HALF
        v,g = zip(*(newton(list(col),z) for col in zip(*(p[k][j] for p in self.polys))))
        # Bound interpolation of each independent beta node error.
        e,f = newton([pm(self.budgets[k][0][j])]*9,z)
        return v,g,e,f


class Section:
    def __init__(self,t,jets):
        self.t,self.jets = t,jets

    def partial(self,x,j=0,r=0,s=0):
        demand(x.lo>=0 and x.hi<=X.hi and 0<=j<=3 and j+r+s<=3 and s<=1,"derivative")
        val = ZERO
        for k in range(5,j-1,-1):
            val = x*val-self.jets[k][r,s]*(factorial(k)//factorial(k-j))
        b = self.t.inv()
        # U has modulus <=.6 on |beta-beta0|<=.4, |d-d0|<=.005.
        h = point(".6")
        rad = point(".4")
        bound = (h*self.t, h+h*b/rad, 2*h*power(b,3)/power(rad,2),
                 6*h*power(b,5)/power(rad,3)+6*h*power(b,4)/power(rad,2))[r]
        return val+pm(bound*remainder(x,j)/power(RHO,s))



def derivatives(sec,x):
    """Envelope derivatives in T (t) and longitudinal field (z)."""
    t = sec.t
    v = lambda j,r,s=0:sec.partial(x,j,r,s)
    m,mt,mz = v(0,0),v(0,1),v(0,0,1)
    a,b,c = v(2,0),v(1,1),v(1,0,1)
    demand(a.hi<0 and mt.lo>0 and m.lo>0,"signs")
    xt,xz = -b/a,-c/a
    u,h,w = v(3,0),v(2,1),v(1,2)
    uz,y = v(2,0,1),v(1,1,1)
    xtt = -(w+2*h*xt+u*xt*xt)/a
    xtz = -(y+h*xz+uz*xt+u*xt*xz)/a
    mtt = v(0,2)+b*xt
    mtz = v(0,1,1)+b*xz
    mttt = v(0,3)+3*w*xt+3*h*xt*xt+u*power(xt,3)
    mttz = v(0,2,1)+w*xz+2*y*xt+2*h*xt*xz+uz*xt*xt+u*xt*xt*xz
    g = 1/(4*m.sqrt())
    p,q = x*m,t*x*mt
    pt = xt*m+x*mt
    ptt = xtt*m+2*xt*mt+x*mtt
    ptz = xtz*m+xt*mz+xz*mt+x*mtz
    qt = x*mt+t*(xt*mt+x*mtt)
    qtt = 2*(xt*mt+x*mtt)+t*(xtt*mt+2*xt*mtt+x*mttt)
    qtz = xz*mt+x*mtz+t*(xtz*mt+xt*mtz+xz*mtt+x*mttz)
    return dict(T=t,x=x,g=g,P=p,Q=q,Rxx=a,Rt=mt,M=m,Mtt=mtt,
        Mttt=mttt,Rxt=b,xt=xt,
        S=t*mt/m,St=(mt+t*mtt)/m-t*mt*mt/(m*m),
        St_direct=(mt+t*v(0,2))/m-t*mt*mt/(m*m),
        St_relax=t*b*xt/m, Pt=pt,Ptt=ptt,Ptz=ptz,Qt=qt,Qtt=qtt,Qtz=qtz,
        gt=-8*power(g,3)*mt,gz=-8*power(g,3)*mz)


def arc(surface,t,d):
    sec = surface.section(t,d)
    a = I(0,X.hi)
    h = lambda x:sec.partial(x,2)
    rx = lambda x:sec.partial(x,1)
    demand(h(a).hi<0 and rx(X).hi<0,"curvature/cut")
    # This call is conditional on F<=0. It must never be used to infer F<=0.
    demand(sec.jets[1][0,0].lo<=0,"outside arc")
    return derivatives(sec,root(a,rx,h))
