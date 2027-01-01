"""Peak derivatives on the closing interval, extending the analytic calculation to signed x."""
from math import comb, factorial

from ft_tc_crossing_strip_fold_peaks import (FoldStrip, FoldSlope, Family, FOLD, WINDOWS,
                                            demand, pair, fmt, point, scaled, box, I, S, root)
from ft_tc_crossing_strip_shift import partials, station
from ft_tc_scale_field import power, pm, ZERO, ONE
from ft_tc_scale_series import mid
from ft_tc_strong_chart import remainder

SIGNED = pm(point(".0013"))


class Response:
    def __init__(self,s):
        self.t,self.a,self.radius,self.h = s.t,s.a,s.radius,s.h

    def val(self,x,j=0,r=0):
        demand(0<=r<=3 and 0<=j<=4,"derivative")
        k = len(self.a)
        y = ZERO
        for i in range(k-1,j-1,-1):
            y = x*y-self.a[i][r]*(factorial(i)//factorial(i-j))
        u = I(x.mag())
        if j<4:
            error = remainder(k,u,j,self.h)
        else:
            z = self.h*self.h
            demand(k>=4 and u.hi<z.lo,"Cauchy range")
            error = sum((comb(j,i)*(factorial(k)//factorial(k-i))*factorial(j-i)
                *power(u,k-i)/power(z-u,1+j-i) for i in range(j+1)),ZERO)/power(z,k)
        return y+pm(self.radius[r]*error)


class Signed:
    """Use the real analytic Taylor germ only to bracket stationary temperatures."""
    def __init__(self,field):
        self.actual = field

    def at(self,t):
        return Response(self.actual.at(t))

    def arc(self,t):
        v = self.at(t).val
        demand(v(SIGNED,2).hi<0 and v(I(SIGNED.lo),1).lo>0>v(I(SIGNED.hi),1).hi,
               "signed stationary field")
        x = root(SIGNED,lambda z:v(z,1),lambda z:v(z,2))
        m,m1 = v(x),v(x,0,1)
        a,b = v(x,2),v(x,1,1)
        dx = -b/a
        d2 = -(v(x,1,2)+2*v(x,2,1)*dx+v(x,3)*dx*dx)/a
        m2 = v(x,0,2)+b*dx
        m3 = v(x,0,3)+3*v(x,1,2)*dx+3*v(x,2,1)*dx*dx+v(x,3)*power(dx,3)
        demand(m.lo>0 and m1.lo>0,"oriented germ")
        return dict(T=t,g=1/(4*m.sqrt()),x=x,P=x*m,Q=t*x*m1,M=m,Mt=m1,Mtt=m2,Mttt=m3,
            xt=dx,xtt=d2,
            Rxx=a,Rxt=b,St=(m1+t*m2)/m-t*m1*m1/(m*m),
            Pt=dx*m+x*m1,Ptt=d2*m+2*dx*m1+x*m2,
            Qt=x*m1+t*(dx*m1+x*m2),Qtt=2*(dx*m1+x*m2)+t*(d2*m1+2*dx*m2+x*m3))


def bracketing(family):
    c = Signed(FoldStrip(family,FOLD))
    def visit(left,right,depth=0):
        t = I(left,right)
        x = c.arc(t)
        if x["Ptt"].hi<0 and x["Qtt"].hi<0:
            return [pair({k:x[k] for k in ("T","Ptt","Qtt","x")})]
        demand(depth<10,"curvature")
        m = (left+right)//2
        return visit(left,m,depth+1)+visit(m,right,depth+1)
    h = WINDOWS["Q"]
    demand(h.lo<WINDOWS["P"].lo<WINDOWS["P"].hi<h.hi,"nesting")
    values = {}
    for key,v in WINDOWS.items():
        a,b = [c.arc(I(s))[key+"t"] for s in (v.lo,v.hi)]
        demand(a.lo>0>b.hi,"peak interval")
        values[key] = pair(dict(cold=a,warm=b))
    pieces = visit(h.lo,h.hi)
    return dict(curvature=pieces,signs=values)


def peak(c,w,key):
    """Refine without assuming the curvature of the whole interval at once."""
    t = WINDOWS[key]
    for _ in range(8):
        if t.hi-t.lo<=scaled(".0006") and c.arc(t)[key+"tt"].hi<0:
            break
        m = mid(t).lo
        s = c.arc(I(m))[key+"t"]
        if s.sign()==1:
            t = I(m,t.hi)
        elif s.sign()==-1:
            t = I(t.lo,m)
        else:
            a,b = (t.lo+m)//2,(t.hi+m)//2
            lo = a if c.arc(I(a))[key+"t"].lo>0 else t.lo
            hi = b if c.arc(I(b))[key+"t"].hi<0 else t.hi
            if (lo,hi)==(t.lo,t.hi):
                break
            t = I(lo,hi)
    return station(c,w,key,t)
