"""Finite-ring photon excess at temperatures too small for direct subtraction."""
import argparse
from math import factorial
import os
from pathlib import Path
from functools import lru_cache

if __name__=="__main__":
    for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

from ft_tc_upper_join import verified
from ft_tc_threshold_gas_spectrum import source, RUN, F, write, demand
from ft_tc_threshold_gas_zero import CODE_ZERO, ERROR, COST, RADIUS, HRAD, AXES
from ft_tc_enclosure import I, S
from ft_tc_strong_cold import interval

CODE_PEAK = CODE_ZERO+("enclosure","strong_cold","threshold_gas_peak")
TMAX = F(".0006")
BUDGET = F(1,10**21)
ONE = I(S)


def thermal():
    """Bounds are independent of n,d at the permitted rows. No dilute-gas truncation."""
    g = F(".25")
    demand(sum(F("2.303")**j/factorial(j) for j in range(20))>10,"log ten")
    def boltz(e,a):
        demand(e>TMAX*F("2.303")*a and e>TMAX,"exponential cap")
        return F(1,10**a)

    eta = 4096*boltz(g,180)*36*(4/g+6/TMAX)/10
    Y = boltz(F(".5"),350)
    W = 4096*boltz(F(".04"),28)
    W0 = 4096*boltz(F(".4"),280)
    # eta covers |delta p_hh|. A,C stand for delta D/Y, delta D_h/Y at h0.
    # ra bounds |n A - T|, rc bounds |n C + Gamma_h|.
    ra = TMAX*(W+W0+Y*(1+W)**2/2)
    rc = 12*(W+Y*(1+W))
    demand(eta<F(1,10**160) and eta<COST and ra<F(1,10**23) and rc<F(1,10**23),"thermal terms")
    # F'_0<-0.02 in the stationary window, |F''_0|<=2000, |D''_0|<=30.
    # |F_T(h0)|/Y <= B/n+T/n+... <1. |h_T-h0|/Y <= 100.
    df = 1000*100**2*Y+eta*100
    dp = 15*100**2*Y+eta*100
    # n*kappa*(P-P0)/Y = B-(1-kappa)T + error.
    error = ra+rc/2+12*(df+dp)
    demand(error<BUDGET and 100*Y+HRAD<RADIUS,"optimizer remainder")
    return dict(T_max=str(TMAX),eta=str(eta),Y=str(Y),W=str(W),W_normal=str(W0),
                nA_error=str(ra),nC_error=str(rc),scaled_error=str(error),budget=str(BUDGET))


def logunit(z):
    """Natural log on [1,2] from the atanh series, outward rounding and an explicit tail."""
    demand(S<=z.lo<=z.hi<=2*S,"log unit")
    w = (z-1)/(z+1)
    q = w*w
    p = w
    s = I(0)
    for j in range(70):
        s = s+p/(2*j+1)
        p = p*q
    demand(2*10**60*9 < 8*141*3**141,"atanh tail")
    return 2*s+I(0,1)


@lru_cache(maxsize=512)
def logat(z):
    demand(z>0,"log positive")
    # Exact binary reduction before the first rounding.
    q = F(z,S)
    k = q.numerator.bit_length()-q.denominator.bit_length()
    y = q/F(2)**k
    if y<1:
        y *= 2
        k -= 1
    demand(1<=y<2,"log reduction")
    return logunit(interval(y))+k*logunit(2*ONE)


def ln(x):
    return I(logat(x.lo).lo,logat(x.hi).hi)


def extreme(n,b,l,k,g):
    """Positive envelope exp(-g/T)*(b-l*T)/(n*k) has a unique maximum."""
    tr = b/l
    tp = 2*tr/(1+(1+4*tr/g).sqrt())
    demand(0<tp.lo<=tp.hi<tr.lo and tr.hi<interval(TMAX).lo,"peak domain")
    def loga(t):
        return (ln((b-l*t)/(n*k))-g/t)/ln(10*ONE)
    return tp,tr,loga


def panel(x):
    n = x["n"]
    B,kappa,gap = (F(x[name]) for name in ("B","kappa","gap"))
    out = dict(n=n,delta=x["delta"],B=str(B),kappa=str(kappa),gap=str(gap))
    demand(F(".07")<kappa<F(".09") and F(".501")<gap<F(".539"),"shape")
    if B+ERROR+BUDGET<0:
        return dict(**out,regime="negative throughout")
    demand(B>ERROR+BUDGET,"sign")
    def envelope(side):
        return extreme(n,interval(B+side*(ERROR+BUDGET)),
                       interval(1-kappa-side*ERROR),
                       interval(kappa-side*ERROR),interval(gap-side*ERROR))

    p0,r0,lo = envelope(-1)
    p1,r1,hi = envelope(1)
    value = I(lo(p0).lo,hi(p1).hi)
    # A lower peak value and unimodality of the upper envelope trap ALL maximizers.
    # The proof requires no monotonicity assumption on the true excess.
    for f in ("1e-7","3e-7","1e-6","3e-6","1e-5","3e-5","1e-4","3e-4",
              "1e-3","3e-3","1e-2","3e-2",".1",".3"):
        rad = interval(f)*p1*p1/interval(gap)
        a,b = I(p1.lo-rad.hi),I(p1.hi+rad.hi)
        if 0<a.lo<p1.lo<=p1.hi<b.lo<r0.lo and max(hi(a).hi,hi(b).hi)<value.lo:
            break
    else:
        raise ValueError("peak bracket")
    tp = I(a.lo,b.hi)
    tr = I(r0.lo,r1.hi)
    ratio = (tr-tp)*interval(gap)/(tp*tp)
    demand(0<ratio.lo and -10**10*S<value.lo<=value.hi<0,"log and ratio")
    return dict(**out,regime="positive cold peak",T_peak=tp.pair(),T_return=tr.pair(),
                log10_excess=value.pair(),gap_time_scaled=ratio.pair(),width_factor=f,
                flank_logs=[hi(a).pair(),hi(b).pair()])


def run(path):
    info = source(CODE_PEAK,[path])
    doc = verified(path)
    demand(doc["passed"] and F(doc["shape_err"])==ERROR and F(doc["h_err"])==HRAD and
           F(doc["R_margin"])==COST and F(doc["radius"])==RADIUS,"stationary inputs")
    bounds = thermal()
    demand([(x["n"],F(x["delta"])) for x in doc["rows"]]==
           [(n,F(s)) for n in AXES for s in AXES[n]],"axes")
    rows = [panel(x) for x in doc["rows"]]
    for x in rows:
        print(x["n"],float(F(x["delta"])),x["regime"],
              [float(q) for q in x.get("log10_excess",[])],flush=True)
    demand(info==source(CODE_PEAK,[path]),"source drift")
    return dict(**info,passed=True,bounds=bounds,rows=rows,
                scope="Finite ring pressure, global in h, cold T interval only. No conclusion about hotter peaks.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zero",type=Path,default=RUN/"zero.json")
    parser.add_argument("--output",required=True,type=Path)
    args = parser.parse_args()
    write(args.output,run(args.zero))
