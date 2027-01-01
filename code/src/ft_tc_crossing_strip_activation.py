"""Exact low-temperature constants near the zero-temperature end of the strip."""
import argparse
from pathlib import Path
from fractions import Fraction as F

from ft_tc_crossing_strip_frost_cold import (point, isolate, verified, provenance,
                                              demand, write, box, CODE)
from ft_tc_crossing_strip_local import BASE

MODULES = (*CODE,"crossing_strip_activation")
DEEP = BASE.parent/"2027-01-01-ft-tc-deep"/"edge.json"


def energies(n):
    size = 1<<n
    return [F(2,5)*(i.bit_count()+(i^(((i<<1)%size)|(i>>(n-1)))).bit_count())
            for i in range(size)]


from fractions import Fraction as F

def ring(n,order=8):
    """Intermediate normalization at |all down>, coefficients of h^k in H0+hV."""
    size = 1<<n
    E = energies(n)
    def field(z):
        return [sum(z[i^(1<<j)] for j in range(n))/2 for i in range(size)]
    vectors = [[F(i==0) for i in range(size)]]
    energy = [F(0)]
    for k in range(1,order+1):
        action = field(vectors[-1])
        energy.append(action[0])
        rhs = [sum(energy[p]*vectors[k-p][i] for p in range(1,k+1))-action[i]
               for i in range(size)]
        demand(rhs[0]==0,"ground component")
        vectors.append([F(0)]+[rhs[i]/E[i] for i in range(1,size)])
    demand(all(not x for x in energy[1::2]),"even spectrum")
    return tuple(x/n for x in energy[2::2])


def excitation(n,ground2):
    """Second-order eigenvalue shifts of a single excitation relative to the ground."""
    N=1<<n
    E=energies(n)
    A=F(6,5)
    P=[x for x in range(N) if E[x]==A]
    demand(P==[1<<i for i in range(n)],"lowest multiplet")
    m=[]
    for x in P:
        row=[]
        for y in P:
            value=sum(F(1,4)/(A-E[j]) for j in range(N)
                      if (j^x).bit_count()==(j^y).bit_count()==1)
            row.append(value-(ground2 if y==x else 0))
        m.append(row)
    return -sum(m[i][i] for i in range(n))/n,sum(x*x for row in m for x in row)/(2*n)


def constants():
    rows = {n:ring(n) for n in (3,4,5,6)}
    demand(rows[3][2]!=rows[4][2] and rows[4][:3]==rows[5][:3] and
           rows[4][3]!=rows[5][3] and rows[5]==rows[6],"spatial order")
    delta = {n:excitation(n,n*rows[n][0]) for n in (4,5,6)}
    s,c = delta[4]
    m,f,v = rows[4][:3]
    m = -m
    demand(len(set(delta.values()))==1 and s==F(5,12) and c==F(25,96) and
           m==F(5,24) and f==0 and v>F(".008"),"defect and ground")
    A = F("1.2")
    K = 1/(16*A**3*F(".8"))
    subleading = F(3625,1728)
    x = c/(2*v)
    p,q = x*m,A*s*x
    barrier = 4*v*x**3/27
    coeff = dict(alpha=m,a6=v,alpha_thermal=s,alpha_T=A*s,
                 F_beta_thermal=c,F_delta=K,
                 edge_leading=c/K,edge_subtraction=subleading/K,
                 x=x,P=p,Q=q,barrier=barrier,R_gain=v*x*x,Q_over_P2=q/p**2,
                 Q_over_P=q/p,barrier_over_P3=barrier/p**3)
    return dict(ground_per_site={str(n):list(map(str,v)) for n,v in rows.items()},
                excitation={str(n):list(map(str,v)) for n,v in delta.items()},
                exact={k:str(v) for k,v in coeff.items()})


def run(folder):
    inputs = [folder/"fold"/"cold.json",folder/"summary.json",DEEP]
    source = provenance(MODULES,inputs)
    cold,data,earlier = map(verified,inputs)
    demand(all(d["passed"] for d in (cold,data,earlier)) and
           box(cold["delta"]).lo==point(".4").lo and data["delta"][0]=="0.398" and
           cold["boundary"]["cubic"]["guaranteed"]=="1/125" and
           any(F(z["delta"])==F(".4") for z in earlier["cases"]),"edge applications")
    radius = isolate(point("33.5"),point("34.5"),point(".24"),point(".398"))
    result = constants()
    demand(source["hashes"]==provenance(MODULES,inputs)["hashes"],"source drift")
    return dict(**source,passed=True,contour=radius,**result,
        scope="Asymptotic coefficients for beta -> infinity, "
              "d=.4+O(beta*exp(-1.2*beta)). P,Q and the barrier constants refer to "
              "d=.4. No numerical onset temperature for these asymptotics is asserted.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
