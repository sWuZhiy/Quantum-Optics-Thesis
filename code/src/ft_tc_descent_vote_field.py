"""Directed kernels of the infinite-chain pressure for finite-size readout tests."""
import argparse
from math import factorial
from pathlib import Path

from ft_tc_descent_size_low import MODULES, TRACES, Fredholm, F, G_ERR, CUT, inputs
from ft_tc_review_witness import (DEN, DEPTH, N, ORDER, END, powers, tail, taylor_exp,
                                  weights, value, positive, far, separation)
from ft_tc_return_size import (I, S, ONE, ZERO, pt, fmt, power, exp, lower, upper,
                               shift, series, box, verified, demand, provenance, write, ROOT)

RUN = ROOT/"results/runs/2027-01-02-ft-tc-descent"
BASE = RUN/"size/low.json"
CODE = (*MODULES,"descent_vote_field")
H = pt(".4375")
CELLS = 4096
UNIT = 10**20


def holdout(p0):
    """A third sign control, not used to tune the two target temperatures."""
    t,xt,center = ".15",".047446053",".542914931398"
    z = Fredholm(TRACES,".38",t,"strong",8,0)
    x,m0 = pt(xt),pt(".21")
    price = m0-value(z,m0,x)/x
    lo,hi = lower(price)-pt("1e-14"),upper(price)+pt("1e-12")
    width = pt(".00016")
    sep = separation(z,lo,ZERO,CUT,ZERO)
    above = positive(z.bracket(hi,CUT),ZERO,CUT)
    co = z.bracket(lo,CUT)
    cells = [positive(co,ZERO,x-width),positive(co,x+width,CUT)]
    guard = far(z,lo)
    mstar = I(lo.lo,hi.hi)
    gc = 1/(4*mstar.sqrt())
    requested = pt(center)+I(-G_ERR.hi,G_ERR.hi)
    demand(requested.lo<gc.lo<=gc.hi<requested.hi,"control coupling")
    location = x+I(-width.hi,width.hi)
    p = mstar*location
    demand((p-p0).hi<0,"control thermal increment")
    return dict(T=t,side=-1,g_set=center,g_star=gc.pair(),M_star=mstar.pair(),
                x_trial=xt,x_star=location.pair(),positive=above,root_cells=cells,
                separation=sep.pair(),far=guard,P=p.pair(),excess=(p-p0).pair())


def remote(z,m):
    """Six-site witness starting at H^2, for a larger tail price gap."""
    tab = powers(z.delta)
    den,(w,) = weights(F(5,DEN)/z.t,DEPTH,0)
    norm = power(z.lam,N)
    a,c = N*z.b*(ONE/5+z.d/2),N*z.b/2
    terms = taylor_exp(N*z.b*m,ORDER+1)
    for k in range(1,ORDER+1):
        num = S*sum(tab[j][k]*w[j] for j in range(2*k,DEPTH+1))
        trunc = I(num//den,-(-num//den))
        err = (1<<N)*power(c,2*k)*tail(upper(a),DEPTH+1-2*k)/factorial(2*k)
        bound = (trunc+I(0,err.hi))/norm
        if k<=z.order:
            demand(not (bound-z.z[N-1][0][k]).sign(),"trace overlap")
        terms[k] -= bound
    k = ORDER+1
    ratio = c*c*END/((2*k+1)*(2*k+2))
    demand(ratio.hi<S and (16*m*m*END).lo>S,"tail domain")
    err = (1<<N)*exp(a)*power(c,2*k)/factorial(2*k)/norm/(1-ratio)
    terms[k] -= upper(err)
    return dict(leaves=positive(list(map(lower,terms[1:])),H*H,END),
                overlap=z.order,tail_error=fmt(err.hi))


def make_kernel(z,s,trial):
    """Enclose beta D_s via the Fredholm determinant and its derivative."""
    xmax = H*H
    co = z.bracket(s,xmax)
    recentered = shift(co,trial)
    fields = [z.field(i,0,xmax) for i in range(9)]

    def evaluate(x):
        demand(0<=x.lo<=x.hi<=xmax.hi,"kernel domain")
        u = exp(-s*z.b*x)
        a = ONE
        q = ZERO
        for i in range(1,9):
            a *= u
            e = series(fields[i],x)
            if i==1:
                tr = e
            q += (-1)**(i+1)*i*e*a
        # The weighted determinant series is alternating after i=8.
        demand((u*tr).hi<8*S,"weighted alternation")
        err = 9*a*e*u*(tr-fields[1][0])/7
        q += I(0,err.hi)
        d = series(co,x) if 2*x.hi<trial.lo else series(recentered,x-trial)
        det = x*d*a
        demand(det.hi>=0,"determinant sign")
        det = I(max(0,det.lo),det.hi)
        # Subleading product C and the sum of subleading eigenvalues.
        c0 = 1-u*(tr-1)
        demand(c0.lo>det.hi,"initial product")
        sub = u*tr-1+det/c0
        floor = I(max(c0.lo,S-sub.hi))
        demand(0<floor.lo<=S,"product lower bound")
        refined = q+det-det*(1-floor)/floor
        low = I(max(floor.lo,refined.lo))
        high = I(min((q+det).hi,(1-u*z.rho).hi))
        demand(det.hi<low.lo<=high.hi<=S,"derivative product")
        return I((det/high).lo,(det/(low-det)).hi)
    return evaluate


def field(ref,n=CELLS):
    t = ref["T"]
    z = Fredholm(TRACES,".38",t,"strong",8,0)
    m = upper(box(ref["M_star"]))
    gap = pt({".125":".00016",".195":".00024",".15":".00017"}[t])
    guard = remote(z,m-gap)
    kernel = make_kernel(z,m,pt(ref["x_trial"]))
    demand(H.lo==H.hi and H.lo%n==0 and S%UNIT==0,"grid")
    step = H.lo//n
    entries = []
    for k in range(n):
        h = I(k*step,(k+1)*step)
        b = kernel(h*h)
        entries.append([b.lo*UNIT//S,-(-b.hi*UNIT//S)])
    return dict(ref=ref,n=n,unit=UNIT,cap=fmt(H.hi),gap=fmt(gap.lo),far=guard,
                values=entries)


def run(base=BASE):
    files = [base,*inputs(TRACES,"strong",8)]
    info = provenance(CODE,files)
    data = verified(base)
    demand(data["passed"] and data["delta"]=="0.38","prior signs")
    p0 = box(data["cold"]["P0"])
    refs = [r["ref"] for r in data["records"]]+[holdout(p0)]
    records = []
    for ref in refs:
        print("field",ref["T"],flush=True)
        records.append(field(ref))
    demand(info==provenance(CODE,files),"input drift")
    return dict(**info,passed=True,threads=1,P0=p0.pair(),records=records,
                scope="Cellwise beta*D at the upper price, not a static approximation.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    path = p.parse_args().output
    demand(not path.exists(),"output exists")
    write(path,run())
