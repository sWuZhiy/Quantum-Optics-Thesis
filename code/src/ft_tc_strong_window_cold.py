"""Local zero-field controls below T=.06 on the low-Delta side of .4."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod

from ft_tc_bridge_thermal import response, point
from ft_tc_enclosure import I, Jet, ONE, ZERO, quartic_box
from ft_tc_open_trace import demand
from ft_tc_upper_bounds import enclose

T0 = point(".06")


@lru_cache(None)
def records(n,d):
    """Table by energy: multiplicity and residues at k=2 and k=4."""
    demand(n in (3,4) and F(".3985")<=d<F(".4"),"cold domain")
    mask = (1<<n)-1
    energy = [d*x.bit_count()+F(2,5)*(x^(((x<<1)&mask)|(x>>(n-1)))).bit_count()
              for x in range(1<<n)]
    out = {e:[F(m),F(0),F(0),F(0)] for e,m in Counter(energy).items()}
    for k in (2,4):
        for sites in product(range(n),repeat=k):
            if any(v%2 for v in Counter(sites).values()):
                continue
            for start in range(1<<n):
                x,path = start,[]
                for i in sites:
                    path.append(energy[x])
                    x ^= 1<<i
                demand(x==start,"closed walk")
                for e,m in Counter(path).items():
                    diff = [1/(v-e) for v in path if e!=v]
                    coeff = prod(diff)/(k*(1<<k))
                    if m==1:
                        out[e][k//2] += coeff
                    else:
                        demand(k==4 and m==2,"pole order")
                        out[e][2] -= coeff*sum(diff)
                        out[e][3] += coeff
    a = d+F(".8")
    f0 = (d-F(".4"))/(16*a**3*(d+F(".4")))
    row = tuple((e,*out[e]) for e in sorted(out))
    demand(row[0]==(0,1,n/(4*a),-n*f0,(n/(4*a))**2/2),"polarized calibration")
    demand(row[1][0]==(3*d if n==3 else a),"lowest excitation")
    return row


def formula(label,edge):
    d = F(label)
    D = point(label)
    E = D+point(".8")
    # All positive excitation factors are in [0, exp(-energy/.06)].
    def factor(e):
        demand(e>=0,"negative gap")
        if not e:
            return ONE
        arg = -enclose(e)/(2*T0)
        weight = arg.exp()*arg.exp()
        return weight if edge else I(0,weight.hi)
    base = 3*d
    u,z,q = factor(base),factor(d+F(".8")),factor(d)
    inv = T0 if edge else I(0,T0.hi)
    def terms(n):
        bottom,*excited = records(n,d)
        s,t,w = map(enclose,bottom[2:])
        U = S = H = ZERO
        for e,m,a,b,c in excited:
            v = factor(e-base)
            U += v*enclose(m)
            S += v*enclose(a)
            H += v*(enclose(c)+inv*enclose(b))
        Z = 1+u*U
        B = (S-s*U)/Z
        Y = ((2*s+u*B)*B/2-(H-(w+t*inv)*U)/Z)/n
        return B/n,Y
    B3,Y3 = terms(3)
    B4,Y4 = terms(4)
    lam = (1+q+((1-q)*(1-q)+4*z).sqrt())/2
    r = (q-z)/(lam*lam)
    U,V = 1+r*r*r,1+r*r*r*r
    ratio = q*lam*lam*lam*lam/((1-factor(F(".8")))*(1-factor(F(".8"))))
    G = U*V*((4-V)*U-(3-U)*V)/(2*(1-r)*(1-r)*(1-r))
    corrected = Y4+r*U*(Y4-Y3)/(1-r)+ratio*G*(B4-B3)*(B4-B3)
    F0 = -enclose(records(4,d)[0][3])/4
    demand(base>F(".06"),"monotonic beta times exponential")
    F4 = F0+(u/T0)*corrected
    # Differentiate (alpha-alpha0)/exp(-beta*E) before taking beta to infinity.
    def jet(x,e):
        return Jet(x,-e*x)
    Q,Z = jet(q,D),jet(z,E)
    H0 = point(".8")-D
    H = jet(factor(F(".8")-d),H0)
    k = 2/(1-Q+((1-Q)*(1-Q)+4*Z).sqrt())
    l = 1+Z*k
    loss = 2*k+k*k+Z*(k*k+2*k*k*k)+Z*Z*k*k*k*k
    s = (-1/E+2*k*(1-Q)/D+k*k*Q*Q*(1-H)/H0-loss/E)/(4*l*l*(1+Z*k*k))
    alpha = 1/(4*E)+z*s.v
    return dict(F0=F0,F=F4,alpha=alpha,alpha0=1/(4*E),correction=corrected,
                alpha_gain_scaled=s.v,alpha_beta_scaled=s.d-E*s.v)


def cold(label):
    edge = formula(label,True)
    out = formula(label,False)
    check = response(T0,point(label))
    exact = quartic_box(T0,point(label),"beta")
    z = (-(point(label)+point(".8"))/T0).exp()
    demand(not (edge["F"]-exact.v).sign() and not (edge["alpha"]-check.v).sign()
           and not (edge["alpha_beta_scaled"]*z+T0*T0*check.d).sign(),"edge cross-check")
    demand(out["F"].hi<0 and out["alpha_beta_scaled"].hi<0 and
           out["alpha_gain_scaled"].lo>0,"cold signs")
    return dict(cold={k:v.pair() for k,v in out.items()},edge={k:v.pair() for k,v in edge.items()},
                base=str(3*F(label)),first=[str(records(n,F(label))[1][0]) for n in (3,4)])
