"""Fixed T=1/8, real field coefficients and temperature derivatives from N=8,9."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import factorial, lcm
from pathlib import Path

from ft_tc_bridge_thermal import response
from ft_tc_enclosure import I, S, ZERO, fmt, scaled
from ft_tc_global_report import write
from ft_tc_low_moments import ORDER, DEPTH, graph, moments
from ft_tc_open_trace import demand
from ft_tc_pair_trace import trace
from ft_tc_scale_field import point, power, pm, provenance
from ft_tc_sextic_box import sextic_box

LABELS = ("0.40005","0.4","0.3999","0.3995","0.399","0.3985")
BETA = point("8")
T = BETA.inv()
RADIUS = point(".08")
HC = point(".28")
LOG = point(".512")
STEP = point("1e-10")
MODULES = ("deep_slice_nodes","bridge_thermal","enclosure","global_report","low_moments",
           "scale_coeff","open_trace","pair_trace","scale_field","sextic_box")


def contour(d):
    """Complex beta disk at this particular d, including d below 0.4."""
    b = BETA-RADIUS
    h = (BETA+RADIUS)*HC/b
    w,v = (-b*(point(".4")+d/2)).exp(),(-b*d).exp()
    den = (b*(point(".4")+d)).exp()
    z0,z1,z2 = [trace(b,d,x,y) for x,y in ((ZERO,ZERO),(h,ZERO),(h,h))]
    off = (z1-z0)/den
    diag = ((z2-2*z1+z0)/den).sqrt()
    gap = (point(".4")-v-w)*(point(".6")-diag)-off
    eps = point(".0005")
    zero = eps*(1-eps-v)-w*w
    demand(min(zero.lo,off.lo,gap.lo)>0 and diag.hi<scaled(".6")
           and (LOG.exp()*point(".6")*(1-eps)).lo>S,"spectral separation")
    return dict(b=fmt(b.lo),h=fmt(h.hi),gap=fmt(gap.lo),zero=fmt(zero.lo))


def traces(n,d):
    """Integer powers via the existing dihedral graph, exact rational d."""
    rows,diag,bonds = graph(n)
    scale = lcm(20,(d/2).denominator)
    longitudinal = int(scale*d/2)
    j,flip = scale//5,scale//2
    data = [(j*bonds[i]-longitudinal*(2*i.bit_count()-n),*adj) for i,*adj in rows]
    demand(longitudinal*2==scale*d and
           (max(abs(u[0]) for u in data)+flip*n//2)*(BETA+STEP).hi<=48*scale*S
           and flip*n%2==0,"moment normalization")
    v = [0]*(len(data)+1)
    for i,_ in diag:
        v[i] = 1
    den = 1
    table = []
    for p in range(DEPTH+1):
        if p:
            v = [u*v[i]+flip*(v[a]+v[b]+v[c]+v[e]+v[f]+v[g]+v[h]+v[k]+v[m])
                 for i,(u,a,b,c,e,f,g,h,k,m) in enumerate(data)]
            v.append(0)
            den *= scale
        row = []
        for k in range(ORDER+1):
            q = S*sum(v[i+k]*w for i,w in diag)
            row.append(I(q//den,-(-q//den)))
        table.append(row)
    demand(table[2][1].lo==table[2][1].hi==S*n*2**(n-2),"second power trace")
    return table


def compute(label):
    demand(label in LABELS and ORDER==7 and DEPTH==300 and
           2**14*2*512*48**301*S<factorial(301),"exponential remainder")
    d = point(label)
    check = contour(d)
    tables = {n:traces(n,Fraction(label)) for n in (8,9)}
    a = moments(BETA,d,tables)
    def derivative(step):
        lo,hi = [moments(b,d,tables) for b in (BETA-step,BETA+step)]
        out = []
        for k,(u,v) in enumerate(zip(lo,hi,strict=True),1):
            m = LOG/((BETA-RADIUS)*power(HC,2*k))
            q = step/RADIUS
            rem = m*q*q/(RADIUS*(1-q*q))
            out.append(-BETA*BETA*((v-u)/(2*step)+pm(rem)))
        return out
    at = derivative(STEP)
    other = derivative(point("1e-8"))
    zero = sextic_box(T,d)
    demand(all(not (u-v).sign() for u,v in zip(at,other,strict=True))
           and not (response(T,d).d+at[0]).sign() and
           all(not (a[i]-zero[k]).sign() for i,k in enumerate(("a2","a4","a6"))),
           "coefficient comparison")
    return dict(delta=label,contour=check,a=[z.pair() for z in a],a_T=[z.pair() for z in at])


def run(workers):
    src = provenance(MODULES)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = []
        for z in pool.map(compute,LABELS):
            print(z["delta"],flush=True)
            rows.append(z)
    demand(src["hashes"]==provenance(MODULES)["hashes"],"source drift")
    return dict(**src,workers=workers,order=ORDER,degree=DEPTH,T=fmt(T.lo),rows=rows,
                beta_radius=fmt(RADIUS.lo),h_radius=fmt(HC.lo),log_max=fmt(LOG.lo),
                beta_step=fmt(STEP.lo),check_step="1e-8")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--workers",type=int,default=2)
    opt = cli.parse_args()
    if opt.output.exists():
        raise FileExistsError(opt.output)
    write(opt.output,run(opt.workers))
