"""Extract the infinite-chain bivariate jet of R from two exact trace jets.

All powers are ordinary Taylor coefficients.  Cauchy majorants control the
remainder in all three variables beta, Delta, and x=h^2 simultaneously.
"""
import argparse
from pathlib import Path

from ft_tc_crossing_scaling_rings import (
    B0, D0, FOLDER, JET, LENGTHS, ORDER, PAIRS, POWER, SOURCES)
from ft_tc_enclosure import I, ONE, S, ZERO, fmt, scaled
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_upper_join import box, verified
from ft_tc_scale_field import provenance

CODES = (*SOURCES,"crossing_scaling_chart","upper_join")
RB, RD, RX, MAJOR = ".04", ".003", ".033", ".08"
DIMS = (B0, D0, RB, RD, RX, MAJOR)
MISSING = (ZERO,)*(len(PAIRS)-1)
IND = {x:i for i,x in enumerate(PAIRS)}
DEG = [i+j for i,j in PAIRS]
CONV = [[(IND[k,l], IND[i-k,j-l]) for k in range(i+1) for l in range(j+1)]
        for i,j in PAIRS]


def pt(z):
    return I(scaled(z))


def power(x,n):
    y = ONE
    for _ in range(n):
        y = y*x
    return y


def analytic_disk():
    """Check Schur contour about the upper constant-path eigenvalue.

    On the contour we bound the off-diagonal block squared using the
    occupation fraction of + spins conditional on 2k flips, Beta(k,k).
    """
    b,d,ub,ud,ux,major = map(pt,DIMS)
    v = (-b*d).exp()
    w = (-b*(pt(".4")+d/2)).exp()
    gap = ((1-v)*(1-v)+4*w*w).sqrt()
    center = (1+v+gap)/2
    radius = pt(".16")
    ed = ub*d+(b+ub)*ud
    ew = pt(".4")*ub+ed/2
    eta = v*(ed.exp()-1)+w*(ew.exp()-1)
    a = b*(pt(".4")+d/2)-ew
    m = b*(pt(".4")-d/2)-ew
    z = b*d-ed
    u = (b+ub)*ux.sqrt()/2
    paths = (u.exp()+(-u).exp())/2-1
    # Bound the integral of exp(-2 a r) over the uniform law by 1/(2a).
    cross_sq = paths*(1/a+(-2*z).exp()/m)
    lower = center-radius-2*paths
    demand(min(a.lo,m.lo,z.lo,lower.lo,(gap-2*radius).lo)>0,"disk denominator")
    effective = eta+cross_sq/lower
    # Difference of the analytic logs at x and 0, divided by beta.
    fmax = 2*radius/((center-radius)*(b-ub))
    demand(effective.hi<radius.lo and fmax.hi<major.lo, "complex disk not isolated")
    return {key:value.pair() for key,value in dict(
        center=center,gap=gap,radius=radius,V_bound=eta,paths=paths,
        cross_sq=cross_sq,lower=lower,effective=effective,fmax=fmax).items()}


class J:
    """Two-variable jet through total degree JET, outward arithmetic."""
    __slots__ = ("coeff",)

    def __init__(self, value):
        if type(value) is int:
            value = I(value*S)
        if isinstance(value,I):
            value = (value,*MISSING)
        demand(len(value)==len(PAIRS),"jet length")
        self.coeff = value

    def __neg__(self):
        return J([-a for a in self.coeff])

    def __add__(self, other):
        if isinstance(other,J):
            return J([a+b for a,b in zip(self.coeff,other.coeff,strict=True)])
        return J([self.coeff[0]+other,*self.coeff[1:]])

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        left = self.coeff
        if not isinstance(other,J):
            return J([z*other for z in left])
        right = other.coeff
        return J([sum((left[i]*right[j] for i,j in terms),ZERO) for terms in CONV])

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other,J):
            return self*other.inv()
        return J([a/other for a in self.coeff])

    def inv(self):
        a = self.coeff
        z = [a[0].inv()]
        for items in CONV[1:]:
            z.append(-z[0]*sum((a[i]*z[j] for i,j in items[1:]),ZERO))
        return J(z)

    def sqrt(self):
        a = self.coeff
        z = [a[0].sqrt()]
        for k,items in enumerate(CONV[1:],1):
            z.append((a[k]-sum((z[i]*z[j] for i,j in items[1:-1]),ZERO))/(2*z[0]))
        return J(z)

    def exp(self):
        a = self.coeff
        z = [a[0].exp()]
        for k,items in enumerate(CONV[1:],1):
            z.append(sum((DEG[i]*a[i]*z[j] for i,j in items[1:]),ZERO)/DEG[k])
        return J(z)


def axis(k, center):
    a = list(J(pt(center)).coeff)
    a[IND[k]] = ONE
    return J(a)


def extract(data):
    demand(data["passed"] and data["pairs"]==[list(x) for x in PAIRS] and
           (data["order"],data["jet"],data["beta"],data["delta"],data["power"])==
           (ORDER,JET,B0,D0,POWER) and LENGTHS==(ORDER+1,ORDER+2),
           "different trace settings")
    b,d = axis((1,0),B0),axis((0,1),D0)
    u,v = ((b*(pt(".2")+s*d/2)).exp() for s in (1,-1))
    gap = ((u-v)*(u-v)+4*(-2*b/5).exp()).sqrt()
    top = (u+v+gap)/2
    denom = top.inv()
    rho = (u+v-gap)*denom/2
    current = J(1)
    rp = [current]
    rows = {}
    for n in range(1,LENGTHS[-1]+1):
        current = current*denom
        rp.append(rp[-1]*rho)
        if n in LENGTHS:
            rows[n] = [current*J([box(z) for z in line]) for line in data["traces"][str(n)]]
            demand(all(not z.sign() for z in (rows[n][0]-1-rp[-1]).coeff),
                   "zero-field trace jet")
    n0,n1 = LENGTHS
    igap = (1-rho).inv()
    iminus = rp[n0-1].inv()*igap
    irho = rho.inv()
    px,qx,logs = [J(1)],[rho],[J(0)]
    powers = {n:([J(1)],[rp[n]]) for n in LENGTHS}
    for k in range(1,ORDER+1):
        residual = []
        for n in LENGTHS:
            # y=x^n implies x y' = n y x'. Omit the unknown degree k.
            out = []
            for r,(co,y) in enumerate(zip((px,qx),powers[n],strict=True)):
                known = sum((((n+1)*i-k)*co[i]*y[k-i] for i in range(1,k)),J(0))/k
                if r:
                    known = known*irho
                out.append(known)
                y.append(known)
            residual.append((rows[n][k]-sum(out))/n)
        a,c = residual
        px.append((c-rho*a)*igap)
        qx.append((a-c)*iminus)
        for n in LENGTHS:
            powers[n][0][k] += n*px[k]
            powers[n][1][k] += n*rp[n-1]*qx[k]
        logs.append(px[k]-sum((i*logs[i]*px[k-i] for i in range(1,k)),J(0))/k)
    temp = b.inv()
    return [[a.pair() for a in (value*temp).coeff] for value in logs[1:]]


def run(file):
    table = extract(verified(file))
    return dict(**provenance(CODES,(file,)),passed=True,order=ORDER,jet=JET,pairs=PAIRS,
                dims=DIMS,disk=analytic_disk(),response=table,
                scope="Infinite chain R=(f(0)-f(h))/x coefficients. First index x power, "
                      "then pairs (beta-B0, Delta-D0) powers. Tail controlled separately.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=FOLDER/"rings.json")
    parser.add_argument("--output",type=Path,default=FOLDER/"chart.json")
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result=run(args.input.resolve())
    write(args.output,result)
    for row in result["response"]:
        print(row[0])
