"""Enclose the first finite-distance correction to the two FT-TC widths.

Bivariate Taylor arithmetic with tangent variable u and inward variable s.
Terms u^i s^j have weight i+2j. Results bound coefficients at the folds,
not the asymptotic remainder at a finite distance.
"""
import argparse
from functools import lru_cache
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import subprocess

from ft_tc_enclosure import I, S, ONE, ZERO, scaled
from ft_tc_global_report import ROOT, OLD, sha, write, demand


class Expansion:
    """Quotient by monomials with weight above 4. No numerical differencing."""
    def __init__(self, value):
        if isinstance(value, dict):
            self.c = value
        else:
            self.c = {(0,0): I(value*S) if isinstance(value, int) else value}

    def __getitem__(self, key):
        return self.c.get(key,ZERO)

    def constant(self):
        return self[0,0]

    def remainder(self):
        return Expansion({k:v for k,v in self.c.items() if k!=(0,0)})

    def __neg__(self):
        return Expansion({k:-v for k,v in self.c.items()})

    def __add__(self, other):
        if not isinstance(other, Expansion):
            other = Expansion(other)
        return Expansion({k:self[k]+other[k] for k in self.c.keys()|other.c.keys()})

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Expansion):
            return Expansion({k:v*other for k,v in self.c.items()})
        result = {}
        for (i,j), v in self.c.items():
            for (p,q), w in other.c.items():
                key = (i+p,j+q)
                if i+p+2*(j+q)<=4:
                    result[key] = result.get(key,ZERO)+v*w
        return Expansion(result)

    __rmul__ = __mul__

    def inv(self):
        z = self.constant().inv()
        rest = self.remainder()*(-z)
        out = Expansion(1)
        for _ in range(4):
            out = 1+out*rest
        return out*z

    def __truediv__(self, other):
        if isinstance(other, Expansion):
            return self*other.inv()
        return Expansion({k:v/other for k,v in self.c.items()})

    def __rtruediv__(self, other):
        return self.inv()*other

    def exp(self):
        base = self.remainder()
        out = Expansion(1)
        for j in range(4,0,-1):
            out = 1+out*base/j
        return out*self.constant().exp()

    def sqrt(self):
        base = self.remainder()/self.constant()
        out = Expansion(1)
        for j in range(4,0,-1):
            out = 1+out*base*(3-2*j)/(2*j)
        return out*self.constant().sqrt()


def integral_factory(beta, delta):
    """Lift the positive simplex integral by duplicating nodes before taking bounds."""
    b, d = beta.constant(), delta.constant()
    bc, dc = (b.lo+b.hi)//2, (d.lo+d.hi)//2
    rb, rd = (b-I(bc)).mag(), (d-I(dc)).mag()
    scaling = b/I(bc)
    time = 1+beta.remainder()/b

    @lru_cache(None)
    def center(xs):
        if xs[0]==xs[-1]:
            value = (-I(bc)*I(xs[0])).exp()
            for i in range(1,len(xs)):
                value = value*I(bc)/i
        else:
            value = (center(xs[:-1])-center(xs[1:]))/I(xs[-1]-xs[0])
        demand(value.lo>0, "loss of divided-difference precision")
        return value

    @lru_cache(None)
    def simplex(nodes):
        xs = tuple(sorted(c+k*dc for c,k in nodes))
        rad = max(rb*abs(c+k*dc)+b.hi*rd*abs(k) for c,k in nodes)
        r = -(-rad//S)
        value = center(xs)*I(-r,r).exp()
        for _ in range(len(nodes)-1):
            value = value*scaling
        return value

    @lru_cache(None)
    def expand(nodes):
        # The energy input is time*E(delta) with an exact constant E(d).
        # Only the nonconstant increments multiply repeated nodes.
        active = tuple(node for node in nodes if node!=(0,0))
        change = {node:-(time*(I(node[0])+node[1]*delta)).remainder() for node in active}
        value = Expansion(simplex(nodes))
        for order in range(1,5):
            for extra in combinations_with_replacement(active,order):
                v = Expansion(1)
                for node in extra:
                    v = v*change[node]
                if v.c:
                    value += v*simplex(tuple(sorted(nodes+extra)))
        for _ in range(len(nodes)-1):
            value = value*time
        return value

    return lambda *nodes: expand(tuple(sorted(nodes)))


def quartic(t0, d0, peak):
    """Same connected quartic expression as quartic_box in both physical axes."""
    u = Expansion({(1,0):ONE})
    s = Expansion({(0,1):ONE})
    b = (t0+(-s if peak else u)).inv()
    delta = d0+(u if peak else -s)
    j = -S//5
    lo, hi = ((-b*(I(j)+k*delta/2)).exp() for k in (-1,1))
    w = (b*I(j)).exp()
    disc = ((lo-hi)*(lo-hi)+4*w*w).sqrt()
    lam = (lo+hi+disc)/2
    p01, p10 = w*w/(lam*(lam-hi)), 1-hi/lam
    pi = [p10*lam/disc, p01*lam/disc]
    p = [[lo/lam,p01],[p10,hi/lam]]
    K = integral_factory(b,delta)
    def flip(l,m,r):
        return (-2*j*m*(l+r),-m)
    z = (0,0)
    single = pair = 0
    means = [0,0]
    for l,m,r in product(range(2),repeat=3):
        q = p[l][m]*p[m][r]
        a = flip(2*l-1,2*m-1,2*r-1)
        means[l] += q*K(z,a,z)
        single += pi[l]*q*K(z,a,z,a,z)
        for k in (0,1):
            c = flip(2*m-1,2*r-1,2*k-1)
            both = (a[0]+c[0]+4*j*(2*m-1)*(2*r-1),a[1]+c[1])
            pair += pi[l]*q*p[r][k]*(2*K(z,a,z,c,z)+2*K(z,a,both,c,z)
                                     +K(z,a,both,a,z)+K(z,c,both,c,z))
    mu = pi[0]*means[0]+pi[1]*means[1]
    contrast = means[1]-means[0]
    tail = pi[0]*pi[1]*contrast*contrast*lam/disc
    return (3*mu*mu/2-single-pair-tail)/(16*b)


def inverse_coefficients(f):
    """Return C, midpoint drift and K for W=C sqrt(s) (1+K s+O(s^2))."""
    a,b = -f[0,1], f[2,0]
    demand(a.lo>0 and b.lo>0 and not f[0,0].sign() and not f[1,0].sign(),"fold test")
    z = a/b
    m = -(f[3,0]*z+f[1,1])/(2*b)
    k = -(b*m*m+(3*f[3,0]*z+f[1,1])*m+f[4,0]*z*z+f[2,1]*z+f[0,2])/(2*a)
    return 2*z.sqrt(),m,k


def box(pair):
    return I(*map(scaled,pair))


def project(fold, widths, peak):
    t,d = box(fold["T"]),box(fold["delta"])
    f = quartic(t,d,peak)
    c,m,k = inverse_coefficients(f)
    def same(x,y):
        demand(not (x-y).sign(),"inconsistent with previous directional derivative")
    normal = box(fold["normal_partial"])
    same(-f[0,1],-normal/(t*t) if peak else normal)
    same(2*f[2,0],box(fold["second" if peak else "T_second_at_fold"]))
    rows = []
    key = "T" if peak else "delta"
    for record in widths:
        if key not in record:
            continue
        s = (t if peak else d)-I(scaled(record[key]))
        leading = c*s.sqrt()
        corrected = leading*(1+k*s)
        width = box(record["width"])
        err = width/leading-1
        residual = width/corrected-1
        rows.append({key:record[key],"s":s.pair(),"width":width.pair(),
                     "leading":leading.pair(),"corrected":corrected.pair(),
                     "relative_first":err.pair(),"relative_second":residual.pair()})
    demand(len(rows)==(7 if peak else 4),"missing section")
    return dict(C=c.pair(),midpoint_drift=m.pair(),K=k.pair(),
                coefficients={f"{i},{j}":v.pair() for (i,j),v in sorted(f.c.items())},
                comparisons=rows)


def evaluate(summary):
    cert = OLD/"certificate.json"
    doc = json.loads(summary.read_text())
    prior = json.loads(cert.read_text())["folds"]
    paths = [Path(__file__).resolve(),Path(__file__).with_name("ft_tc_enclosure.py"),cert,summary]
    out = dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
               seed=None, J="-0.2",omega="1",hashes={p.relative_to(ROOT).as_posix():sha(p) for p in paths})
    for key in ("peak","touch"):
        demand(all(prior[key][k]==doc["folds"][key][k] for k in ("T","delta")),"fold mismatch")
        out[key] = project(prior[key],doc["widths"],key=="peak")
    return out


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--summary",required=True,type=Path)
    cli.add_argument("--output",required=True,type=Path)
    args = cli.parse_args()
    result = evaluate(args.summary.resolve())
    for name in ("peak","touch"):
        print(name, result[name]["K"])
        for row in result[name]["comparisons"]:
            print(float(row["relative_first"][0]), float(row["relative_second"][0]))
    write(args.output,result)
