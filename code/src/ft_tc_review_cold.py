"""Independent two-neighbour Kubo check for FT-TC (no previous project modules).

All proof evaluations use directed decimal intervals. The t partial is
taken after normalization by the probability of one mixed pair. The
normalization does not change zeros. For the infinite tail see theory.
"""
import argparse
from decimal import Context, Decimal as D, ROUND_CEILING, ROUND_FLOOR
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import platform
import subprocess


ROOT = Path(__file__).resolve().parents[2]
PRECISION = 38
DOWN = Context(prec=PRECISION, rounding=ROUND_FLOOR)
UP = Context(prec=PRECISION, rounding=ROUND_CEILING)
NEAR = Context(prec=PRECISION)


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


class Box:
    __slots__ = "lo", "hi"

    def __init__(self, a, b=None):
        if isinstance(a, float) or isinstance(b, float):
            raise TypeError("decimal endpoints required")
        self.lo = D(a)
        self.hi = self.lo if b is None else D(b)
        check(self.lo <= self.hi, "empty interval")

    def __neg__(self):
        return Box(self.hi.copy_negate(), self.lo.copy_negate())

    def __add__(self, other):
        if isinstance(other, int):
            other = Box(other)
        if not isinstance(other, Box):
            return NotImplemented
        return Box(DOWN.add(self.lo, other.lo), UP.add(self.hi, other.hi))

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            other = Box(other)
        if not isinstance(other, Box):
            return NotImplemented
        a, b, c, d = self.lo, self.hi, other.lo, other.hi
        if a >= 0 and c >= 0:
            return Box(DOWN.multiply(a,c), UP.multiply(b,d))
        if b <= 0 and d <= 0:
            return Box(DOWN.multiply(b,d), UP.multiply(a,c))
        return Box(min(DOWN.multiply(x,y) for x in (a,b) for y in (c,d)),
                   max(UP.multiply(x,y) for x in (a,b) for y in (c,d)))

    __rmul__ = __mul__

    def inv(self):
        check(not (self.lo <= 0 <= self.hi), "division by zero")
        return Box(DOWN.divide(1,self.hi), UP.divide(1,self.lo))

    def __truediv__(self, other):
        if isinstance(other, int):
            other = Box(other)
        return self * other.inv()

    def __rtruediv__(self, other):
        return other*self.inv()

    def sqrt(self):
        return Box(NEAR.next_minus(NEAR.sqrt(self.lo)), NEAR.next_plus(NEAR.sqrt(self.hi)))

    def exp(self):
        return Box(exp_lo_hi(self.lo).lo, exp_lo_hi(self.hi).hi)

    def halves(self):
        m = NEAR.divide(NEAR.add(self.lo,self.hi),2)
        check(self.lo < m < self.hi, "resolution")
        return Box(self.lo,m), Box(m,self.hi)

    def pair(self):
        return [str(self.lo),str(self.hi)]


@lru_cache(maxsize=32768)
def exp_lo_hi(x):
    y = NEAR.exp(x)
    return Box(NEAR.next_minus(y), NEAR.next_plus(y))


@lru_cache(maxsize=32768)
def response_at(t,h):
    """tanh(t h/2)/h at a nonnegative point."""
    if not h:
        return Box(t)/2
    return (2/(1+(-Box(t)*Box(h)).exp())-1)/Box(h)


def response(t,h):
    return Box(response_at(t.lo,h.hi).lo,response_at(t.hi,h.lo).hi)


def logistic(t,h):
    return 1/(1+(-t*h).exp())


def slope(t,z,derivative=False):
    """Normalized first derivative F and optionally its t derivative."""
    u,v = 1+z,1-z
    e = (-t).exp()
    d = 2*logistic(t,z)-1
    d = Box(max(0,d.lo),d.hi)
    k = 1-d*d
    r = (d*d+e*k).sqrt()
    r = Box(r.lo,min(1,r.hi))
    ir = r.inv()
    j = ir/(1+r)
    w = (1+z*d)*ir*ir/2+j
    b = (d+z)*(1+ir)*(1+ir)/4
    c = 1+z*d*ir-e*k*w+k*z*d*ir*ir/2
    a,p,q = response(t,z),response(t,u),response(t,v)
    x,y = logistic(t,u),logistic(t,v)
    g = (r+d)*x+(r-d)*y+k-b*(q-p)-c*(2*a-p-q)
    if not derivative:
        return g
    dt = z*k/2
    rt = k*(z*d-e*(1+z*d))*ir/2
    it = -rt*ir*ir
    wt = z*dt*ir*ir/2+(1+z*d)*ir*it-rt*(1+2*r)*j*j
    bt = dt*(1+ir)*(1+ir)/4+(d+z)*(1+ir)*it/2
    ct = (z*(dt*ir+d*it)+e*k*((1+z*d)*w-wt)
          +z*k*((dt-z*d*d)*ir*ir/2+d*ir*it))
    pt,qt = 2*x*(1-x),2*y*(1-y)
    gt = ((rt+dt)*x+(rt-dt)*y+(r+d)*u*pt/2+(r-d)*v*qt/2-z*d*k
          -bt*(q-p)-b*(qt-pt)-ct*(2*a-p-q)-c*(k-pt-qt))
    return g,gt


def cover():
    """Adaptive sign, transversality and margin at every accepted leaf."""
    counts = [0,0,0]
    margins = [D("Infinity")]*3
    trace = sha256()
    def visit(t,z,mode,depth=0):
        g = slope(t,z)
        if g.lo > 0 and mode != 1:
            kind,gap = 0,g.lo
        elif g.hi < 0 and mode != 0:
            kind,gap = 1,g.hi.copy_negate()
        elif mode == 2 and (gt := slope(t,z,True)[1]).hi < 0:
            kind,gap = 2,gt.hi.copy_negate()
        else:
            check(depth<55,"t-z cover exhausted")
            if t.hi-t.lo > 9*(z.hi-z.lo):
                for half in t.halves():
                    visit(half,z,mode,depth+1)
            else:
                for half in z.halves():
                    visit(t,half,mode,depth+1)
            return
        counts[kind] += 1
        margins[kind] = min(margins[kind],gap)
        trace.update(repr((kind,t.pair(),z.pair(),str(gap))).encode("ascii"))
    for a,b,mode in [(0,"2.73",0),("2.73","4.80",2),("4.80",10,1)]:
        visit(Box(a,b),Box(0,".55"),mode)
    return dict(cases=["positive","negative","downward"],counts=counts,
                minimum_margins=list(map(str,margins)),trace=trace.hexdigest())


ZERO,ONE = Box(0),Box(1)


class Jet:
    """Function, z derivative, second z derivative."""
    __slots__ = "v","d","dd"

    def __init__(self,v,d=ZERO,dd=ZERO):
        self.v = Box(v) if isinstance(v,int) else v
        self.d,self.dd = d,dd

    def __neg__(self):
        return Jet(-self.v,-self.d,-self.dd)

    def __add__(self,other):
        if not isinstance(other,Jet):
            return Jet(self.v+other,self.d,self.dd)
        return Jet(self.v+other.v,self.d+other.d,self.dd+other.dd)

    __radd__ = __add__

    def __sub__(self,other):
        return self+(-other)

    def __rsub__(self,other):
        return -self+other

    def __mul__(self,other):
        if not isinstance(other,Jet):
            return Jet(self.v*other,self.d*other,self.dd*other)
        return Jet(self.v*other.v,self.d*other.v+self.v*other.d,
                   self.dd*other.v+2*self.d*other.d+self.v*other.dd)

    __rmul__ = __mul__

    def inv(self):
        y = self.v.inv()
        d = -self.d*y*y
        return Jet(y,d,-(self.dd*y+2*self.d*d)*y)

    def __truediv__(self,other):
        if isinstance(other,int):
            return self*Box(other).inv()
        return self*other.inv()

    def sqrt(self):
        y = self.v.sqrt()
        d = self.d/(2*y)
        return Jet(y,d,(self.dd-2*d*d)/(2*y))


def logistic_j(t,h,s):
    a = logistic(t,h)
    d = t*a*(1-a)
    return Jet(a,d*s,t*d*(1-2*a))


def response_j(t,h,s):
    a = response(t,h)
    x = 2*logistic(t,h)-1
    if h.hi <= D(".05"):
        # Integrate sech^2(hu) and its derivatives for 0 <= u <= t/2.
        m = Box(0,x.hi)
        r = t/2
        v = 2*(1-m*m)*(3*m*m-1)*r*r*r/3
        return Jet(a,-s*m*r*r,v)
    check(h.lo>0, "zero field needs regular representation")
    d = (t/2*(1-x*x)-a)/h
    return Jet(a,d*s,(-t*t*x*(1-x*x)/2-2*d)/h)


def z_derivatives(t,z):
    u,v = 1+z,1-z
    f = Jet(z,ONE)
    e = (-t).exp()
    d = 2*logistic_j(t,z,1)-1
    k = 1-d*d
    r = (d*d+e*k).sqrt()
    ir = r.inv()
    w = (1+f*d)*ir*ir/2+ir/(1+r)
    b = (d+f)*(1+ir)*(1+ir)/4
    c = 1+f*d*ir-e*k*w+k*f*d*ir*ir/2
    a,p,q = response_j(t,z,1),response_j(t,u,1),response_j(t,v,-1)
    x,y = logistic_j(t,u,1),logistic_j(t,v,-1)
    return (r+d)*x+(r-d)*y+k-b*(q-p)-c*(2*a-p-q)


def track():
    """Enclose all folds of the stationary t as a function of z."""
    counts = [0]*5
    margins = [D("Infinity")]*5
    trace = sha256()
    def visit(t,z,mode,depth=0):
        g = slope(t,z)
        if g.lo>0:
            kind,gap = 0,g.lo
        elif g.hi<0:
            kind,gap = 0,g.hi.copy_negate()
        elif mode == 1 and (v := z_derivatives(t,Box(0,z.hi)).dd.hi)<0:
            kind,gap = mode,v.copy_negate()
        elif mode == 2 and (v := z_derivatives(t,z).d.hi)<0:
            kind,gap = mode,v.copy_negate()
        elif mode == 3 and (v := z_derivatives(t,z).dd.lo)>0:
            kind,gap = mode,v
        elif mode == 4 and (v := z_derivatives(t,z).d.lo)>0:
            kind,gap = mode,v
        else:
            check(depth<48,"locus subdivision")
            if t.hi-t.lo > 7*(z.hi-z.lo):
                for half in t.halves():
                    visit(half,z,mode,depth+1)
            else:
                for half in z.halves():
                    visit(t,half,mode,depth+1)
            return
        counts[kind] += 1
        margins[kind] = min(margins[kind],gap)
        trace.update(repr((kind,t.pair(),z.pair(),str(gap))).encode("ascii"))
    for a,b,mode in [(0,".009",1),(".009",".05",2),(".05",".44",2),
                     (".44",".48",3),(".48",".55",4)]:
        visit(Box("2.73","4.80"),Box(a,b),mode)
    return dict(cases=["nonroot","near_zero","decreasing","upward","increasing"],
                counts=counts,minimum_margins=list(map(str,margins)),trace=trace.hexdigest())


def alpha(t,z):
    e = (-t).exp()
    d = 2*logistic(t,z)-1
    r = (d*d+e*(1-d*d)).sqrt()
    m = d/r
    w = e*(1-d*d)/(r*(1+r)*(1+r))
    plus = (1+m)/2-w
    minus = (1-m)/2-w
    return (plus*response(t,1+z)+minus*response(t,1-z)+2*w*response(t,z))/Box("3.2")


def isolate():
    z = Box(".4633715621969125",".4633715621969127")
    t = Box("2.73939327688782","2.73939327688784")
    edges = Box("2.7393932768878319108","2.7393932768878319110")
    records = []
    for h,time,sign in [(z,t,0),(Box(z.lo),edges,-1),(Box(z.hi),edges,1)]:
        a,b = slope(Box(time.lo),h),slope(Box(time.hi),h)
        check(a.lo>0 and b.hi<0,"fold time bracket")
        y = z_derivatives(time,h)
        check(not sign or (sign*y.d).lo>0,"fold directions")
        records.append(dict(t=time.pair(),z=h.pair(),left=a.pair(),right=b.pair(),
                            z_derivative=y.d.pair()))
    s = Box(".8")
    a = alpha(t,z)
    gt = slope(t,z,True)[1]
    gzz = z_derivatives(t,z).dd
    curvature = gzz/(s*t*t*gt)
    check(curvature.hi<0,"strict maximum")
    return dict(delta=(s*z).pair(),T=(s/t).pair(),alpha=a.pair(),
                g=(1/(4*a.sqrt())).pair(),T_DeltaDelta=curvature.pair(),faces=records)


def analytic_margins():
    # Conditions used after t=10, rational splits at z=.2,.4.
    check((-Box(5)).exp().hi < D(".007"),"exp tail")
    for x,y in ((1,".76"),(2,".96"),("2.75",".99")):
        check((2*logistic(Box(x),Box(2))-1).lo>D(y),"tanh")
    limits = []
    for z0,z1,y in ((0,".2",".76"),(".2",".4",".96"),(".4",".55",".99")):
        a,p,q = Box(y)/Box(z1),1/(1+Box(z0)),1/(1-Box(z1))
        bound = 2*a-p-q
        check(bound.lo>0,"thermal gap")
        if z0 == 0:
            gap = Box(".493")*bound
        else:
            check((1-Box(".007")-Box(".007")*Box(".007")/(2*Box(".76")*Box(".76"))).lo>D(".96"),
                  "thermal rate")
            gap = 2*Box(".96")*(a-p)
        gap = gap-2-Box(".000049")
        check(gap.lo>0,"tail reserve")
        limits.append(gap.pair())
    return limits


def prior_box(path):
    prior = json.loads(path.read_bytes())
    t = Box(".8")/Box(*prior["T"])
    z = Box(*prior["delta"])/Box(".8")
    a = alpha(t,z)
    h = slope(t,z)
    check(h.lo<=0<=h.hi,"prior zero excluded")
    ref = Box(*prior["constants"]["alpha"])
    check(a.lo<=ref.lo<=ref.hi<=a.hi,"prior alpha mismatch")
    return dict(alpha=a.pair(),normalized_slope=h.pair())


def run():
    prior = ROOT/"results/runs/2027-01-01-ft-tc-scaleup/field/fold.json"
    hashes = {p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest()
              for p in (Path(__file__).resolve(),prior)}
    return dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                python=platform.python_version(),hashes=hashes,seed=None,J="-0.2",omega="1",
                T="all positive",delta=["0","0.44"],decimal_precision=PRECISION,
                analytic_margins=analytic_margins(),slope_cover=cover(),curve_cover=track(),
                maximum=isolate(),tricritical_compatibility=prior_box(prior),passed=True,
                scope="Zero-field quadratic response only. No independent finite-h or a4 test.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    output = parser.parse_args().output
    if output.exists():
        raise FileExistsError(output)
    report = run()
    output.parent.mkdir(parents=True,exist_ok=True)
    with output.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(report,stream,indent=2)
        stream.write("\n")
    print(report["maximum"])
