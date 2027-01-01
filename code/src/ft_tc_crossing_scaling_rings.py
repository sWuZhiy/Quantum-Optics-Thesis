"""Closed traces for local infinite-chain response coefficients, exact arithmetic.

Each integer power of -H is reduced under D_n and transposition.  Longitudinal
and transverse fields stay symbolic.  A complex norm bound controls truncation.
No assumption on convergence of the finite ring sequence is needed.
"""
import argparse
from fractions import Fraction
from math import factorial
from pathlib import Path

from ft_tc_enclosure import I, S, fmt, scaled
from ft_tc_global_report import ROOT, write
from ft_tc_independent_rings import orbits
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance

FOLDER = ROOT/"results"/"runs"/"2027-01-02-ft-tc-crossing"/"scaling"
SOURCES = ("crossing_scaling_rings", "enclosure", "independent_rings",
           "open_trace", "scale_field", "global_report")
B0, D0 = "4.6751088067", ".0448192072"
ORDER, JET, POWER = 6, 12, 160
LENGTHS = (7,8)
PAIRS = tuple((u,i-u) for i in range(JET+1) for u in range(i+1))


def series_bound(n):
    """|b-B0|, |Delta-D0|, |h| <= 1/5. Cauchy after truncating exp."""
    radius = Fraction(1,5)
    norm = (Fraction(B0)+radius)*n*(radius+(Fraction(D0)+radius)/2+radius/2)
    demand(norm<17 and POWER+2>34, "exponential norm")
    demand((2 << n)*17**(POWER+1)*5**(2*ORDER+JET)*S < factorial(POWER+1),
           "joint coefficient tail")


def integer_traces(n):
    """Coefficient [u^q h^(2k)] tr((D*diag + u*Z + h*X)^p).

    Here diag is the diagonal of -H at D0. Z=-sum sigma_z and X=sum sigma_x.
    The physical u and h in -H bring extra factors 1/2 in the next function.
    """
    series_bound(n)
    den = (Fraction(D0)/2).denominator
    num = int(den*Fraction(D0)/2)
    demand(den%5 == 0 and 2*num*S == den*scaled(D0), "center")
    rows, diag, bonds = orbits(n,ORDER)
    data = []
    for site, links in rows:
        z = n-2*site.bit_count()
        data.append((len(data),den//5*bonds[site]+num*z,z,*links))
    empty = [0]*(1+len(rows))
    powers = [empty]*(JET+1)
    powers[0] = empty.copy()
    for idx,_ in diag:
        powers[0][idx] = 1
    for p in range(POWER+1):
        if p:
            # Descending q retains the previous power at q-1.
            for q in range(min(JET,p),-1,-1):
                v = powers[q]
                lower = powers[q-1] if q else empty
                col = [a*v[i]+z*lower[i]+v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[j]+v[k]
                       for i,a,z,b,c,d,e,f,g,j,k in data]
                col.append(0)
                powers[q] = col
        yield p,den,[[sum(count*v[i+k] for i,count in diag) for k in range(ORDER+1)]
                     for v in powers]


def ring(n):
    beta = Fraction(B0)
    coeff = [[0]*len(PAIRS) for _ in range(ORDER+1)]
    frac = [(S*beta.numerator**p,beta.denominator**p*factorial(p))
            for p in range(POWER+1)]
    for p,den,tab in integer_traces(n):
        powden = [den**k for k in range(p+1)]
        for j,(u,q) in enumerate(PAIRS):
            if max(u,q)>p:
                continue
            m,d = frac[p-u]
            d *= factorial(u)
            for k in range(min(ORDER,(p-q)//2)+1):
                # [z^u] (B0+z)^p / p! = B0^(p-u)/[(p-u)! u!].
                r = q+2*k
                coeff[k][j] += m*tab[q][k]//((d*powden[p-r]) << r)
    # One downward rounding for each p plus a two-sided 1/S tail.
    return [[I(z-1,z+POWER+2).pair() for z in row] for row in coeff]


def run():
    return dict(**provenance(SOURCES),passed=True,beta=B0,delta=D0,
                pairs=PAIRS,power=POWER,order=ORDER,jet=JET,
                traces={str(n):ring(n) for n in LENGTHS},
                scope="Finite traces. Taylor coefficients indexed by x=h^2 power, "
                      "then (beta-B0, Delta-D0) powers in pairs. Outward intervals.")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=FOLDER/"rings.json")
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run())
