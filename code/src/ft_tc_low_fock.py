"""Uniform Fock projection error via a positive spin envelope, no fitted tail."""
import argparse
from math import comb, isqrt
from pathlib import Path

from ft_tc_enclosure import I, S, fmt
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, power, provenance

L = 30
B = 95     # penalty, units 0.1
C = 34     # positive-series shift
D = 10**6  # scale of the matrix elements
G = 548000
TEMPS = (125,131)  # units .001


def kernel(n,r):
    """Upper nonnegative entries of C-H_env in total spin n/2-r."""
    d = n-2*r+1
    rows = []
    for j in range(L):
        for k in range(r,n-r+1):
            q = (C-j)*D + (B*D//10 if j==L-1 else 0)
            q -= k*400100+(800000 if 0<k<n else 0)
            links = []
            for i in (j-1,j+1):
                for u in (k-1,k+1):
                    if 0<=i<L and r<=u<=n-r:
                        m = max(k,u)
                        z = G*G*max(i,j)*(m-r)*(n-r+1-m)
                        v = isqrt(z//n)
                        if n*v*v<z:
                            v += 1
                        links.append((d*i+u-r,v))
            demand(q>=0 and len(links)<=4,"entry sign")
            rows.append((q,*(links+[(0,0)]*(4-len(links)))))
    return rows,d


def terminal(n,r,temp):
    """Bound trace at m=L-1 by the sum of entries of this diagonal block."""
    rows,d = kernel(n,r)
    norm = max(q+sum(a for _,a in links) for q,*links in rows)
    v = [0]*(len(rows)-d)+[S]*d
    num = S*d
    den = w = S
    for p in range(1,1801):
        u = temp*D*p
        v = [(1000*(q*t+a*v[i]+b*v[j]+c*v[k]+e*v[l])+u-1)//u
             for t,(q,(i,a),(j,b),(k,c),(l,e)) in zip(v,rows,strict=True)]
        num += sum(v[-d:])
        w = (1000*C*w)//(temp*p)
        den += w
        # Beyond p the true vector tail has infinity norm <= ||v_p||.
        if 2000*norm <= temp*D*(p+1) and max(v)*10**46<den:
            upper = ((num+d*max(v))*S+den-1)//den
            return I(upper),p
    raise ArithmeticError("tail did not converge")


def sector(n):
    blocks = []
    total = 0
    for r in range(n//2+1):
        mult = comb(n,r)-(comb(n,r-1) if r else 0)
        total += (n-2*r+1)*mult
        vals = [terminal(n,r,t) for t in TEMPS]
        blocks.append(dict(r=r,mult=mult,upper=[fmt(x.hi) for x,p in vals],
                           terms=[p for x,p in vals]))
    demand(total==2**n,"multiplicity")
    weights = [sum(point(z["upper"][i]).hi*z["mult"] for z in blocks) for i in (0,1)]
    return blocks,I(max(weights))


def budget(n,top):
    b = point("9.5")
    slope = point(".9")-n*power(point(".548"),2)/b
    demand((slope*L-b).lo>=8*S and slope.lo>point(".55").hi,"high block")
    temp = point(".131")
    geom = (-point(".55")/temp).exp()
    # For the dimensionless tilt H -> H - .1 n_ph 1_{n_ph>=L}.
    high = (2**n)*power((-point("2")/temp).exp(),4)/(1-geom)
    loss = b*top/point(".125")+high
    distance = (loss/2).sqrt()
    tail_mean = temp*loss*10
    mean = ((L-1)*distance+tail_mean)/n
    demand(mean.hi<point(".000002").lo,"poor projection accuracy")
    return dict(edge=top,high=high,logZ=loss,trace_distance=distance,
                omitted_number=tail_mean,photon_density=mean)


def run():
    demand(C==34 and B==95 and L==30 and D==10**6 and G==548000 and TEMPS==(125,131),
           "proof settings")
    rows = []
    for n in (4,6,8,10):
        blocks,top = sector(n)
        upper = {k:fmt(v.hi) for k,v in budget(n,top).items()}
        rows.append(dict(N=n,sectors=blocks,upper=upper))
        print(n,upper["trace_distance"],flush=True)
    return dict(**provenance(("low_fock","global_report","open_trace","scale_field","enclosure")),
                passed=True,levels=L,g=["0","0.548"],T=["0.125","0.131"],
                delta_min="0.4001",rows=rows)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    path = cli.parse_args().output
    if path.exists():
        raise FileExistsError(path)
    write(path,run())
