"""Rigorous finite quantum ring readout above/below the T=0 coherent jump.

Use one quadrature and one abstention gate at fixed temperature. All
comparisons are in directed 60-place arithmetic, with explicit field tails.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

from ft_tc_crossing_fredholm import (I, S, ONE, ZERO, Fredholm, pt, fmt, series,
    exp, power, lower, upper, demand, inputs)
from ft_tc_crossing_levels import shift, value, positive, separation
from ft_tc_global_report import ROOT, write
from ft_tc_review_witness import far, TRACES, CODE, CUT
from ft_tc_scale_field import box, provenance
from ft_tc_strong_size_kernel import quantum
from ft_tc_upper_join import verified

SOURCES = tuple(dict.fromkeys((*CODE,"strong_size_kernel","return_size")))
BASELINE = ROOT/"results/runs/2027-01-02-ft-tc-excess/zero/zero.json"
TRIALS = ((".125",".025966289",".545388991162",1),
          (".15",".023397899",".545253977385",-1))
CAP = pt(".25")
PRICE = pt(".000001")
GATE = pt(".04")
NS = (30, 100, 200, 300, 500, 800, 1000, 1500, 2000, 2500, 3000, 4000,
      5000, 6000, 8000, 10000, 15000, 20000, 30000)
G_ERR, GAIN = pt(".0000000001"), pt(".001")
TARGET = pt(".005")


def contrast(p0,p,side):
    """Set conservative thresholds at most halfway to the zero line."""
    demand((p-p0).sign()==side, "wrong thermal orientation")
    # All P-P0 are outside this open band around the midpoint of P.
    budget = lower(p-p0 if side>0 else p0-p)/2-(upper(p)-lower(p))
    demand(budget.lo>0, "baseline separation")
    return ((lower(p)-lower(budget)).sqrt(),(upper(p)+lower(budget)).sqrt())


def reference(t,trial,center,side,p0):
    z = Fredholm(TRACES,".39",t,"strong",8,0)
    x = pt(trial)
    a = pt(".21")
    y = a-value(z,a,x)/x
    m = upper(y)+pt("1e-14")
    gap = separation(z,m-PRICE,ZERO,CUT,ZERO)
    level = z.bracket(m,CUT)
    # At the true coexistence price D is everywhere nonnegative. Use m,
    # a certified upper price, to generate a nonnegative reference shape.
    top = positive(level,ZERO,CUT)
    out = positive(z.bracket(m-PRICE,CUT),CAP*CAP,CUT)
    guard = far(z,m-PRICE)
    low = lower(y)-pt("1e-14")
    width = pt(".000015") if t==".125" else pt(".000006")
    order = z.bracket(low,CUT)
    roots = [positive(order,ZERO,x-width),positive(order,x+width,CUT)]
    mstar = I(low.lo,m.hi)
    gc = 1/(4*mstar.sqrt())
    gc_set = pt(center)+I(-G_ERR.hi,G_ERR.hi)
    demand(gc_set.lo<gc.lo<=gc.hi<gc_set.hi,"requested coupling")
    real = 1/(16*gc_set*gc_set)
    co = x+I(-width.hi,width.hi)
    p = mstar*co
    markers = contrast(p0,p,side)
    demand(0<(m-real).hi<PRICE.lo//10, "far pressure")
    cert = dict(T=t,side=side,g_set=center,g=gc_set.pair(),g_star=gc.pair(),
                x_trial=trial,M_star=mstar.pair(),m_actual=real.pair(),
                x_star=co.pair(),P=p.pair(),excess=(p-p0).pair(),
                median_edges=[q.pair() for q in markers],positive=top,
                separation=gap.pair(),outside=out,root_cells=roots,far=guard)
    return z,m,real,x,level,cert


def cuts(stop,n):
    """Dyadic radial bands about both wells in the field coordinate."""
    end = S//2**14
    start = 0
    edges = [0]
    while start<stop:
        v = min(stop,end)
        edges.extend(start+(v-start)*i//n for i in range(1,n+1))
        start = v
        end *= 2
    return edges


def partition(h,n):
    a = h.lo//2
    return sorted(set([*cuts(a,n),
        *[h.lo-v for v in cuts(h.lo-a,n)],
        *[h.lo+v for v in cuts(CAP.hi-h.lo,n)]]))


def field_table(z,m,real,trial,level,n):
    """Cells for true energy and measured amplitude, before bridge corrections."""
    center = lower(trial.sqrt())
    shifted = shift(level,trial)
    edges = partition(center,n)
    trace = z.field(1,0,CUT)
    rows = []
    for l,r in zip(edges,edges[1:]):
        h = I(l,r)
        x = h*h
        polynomial = series(level,x) if r<=center.lo//2 else series(shifted,x-trial)
        u = exp(-m*x*z.b)
        det = polynomial*x*power(u,8)
        demand(det.hi>=0, "positive Fredholm determinant")
        tr = series(trace,x)
        # Product over the subleading eigenvalues of I - u K/lambda_0.
        c = 1-u*(tr-1)
        demand(c.lo>det.hi, "initial product")
        floor = 2-u*tr-det/c
        floor = I(max(c.lo,floor.lo))
        ceil = 1-u*z.rho
        demand(det.hi<floor.lo<=ceil.hi, "product ordering")
        bD = I(max(0,(det/ceil).lo),(det/(floor-det)).hi)
        action = bD+z.b*x*(real-m)
        rows.append((h*real.sqrt(),I(r-l),action))
    demand(edges[0]==0 and edges[-1]==CAP.hi, "field cells")
    return rows


def static(rows,z,m,real,n):
    price = lower(PRICE+real-m)
    k = n*z.b*price
    tail = upper(exp(-k*CAP*CAP)/(2*k*CAP))
    masses = []
    omitted = tail
    for y,width,energy in rows:
        a = energy*n
        if a.lo>36*S:
            omitted += width*pt("3e-16")
            continue
        contribution = exp(-a)*width
        masses.append((y,contribution))
    demand(exp(pt("-36")).hi<pt("3e-16").lo, "small weights")
    return masses,omitted


def variances(z,n):
    # For the lower convolution the oscillator centroid mode is removed.
    r = exp(-z.b)
    oscillator = ((1+r)/(1-r)-2/z.b)/(4*n)
    bridge = z.b/(8*n)
    demand(0<oscillator.lo<=oscillator.hi<=bridge.hi,"bridge variances")
    return upper(oscillator),upper(bridge)


@lru_cache(maxsize=20000)
def tail(distance,variance):
    """Normal tail <= exp(-z^2/2)/2, with distance and variance scaled by S."""
    demand(distance>=0 and variance>0,"normal tail")
    if distance*distance >= 64*S*variance:
        return upper(pt("7e-15"))
    return upper(exp(-(I(distance)*I(distance))/(2*I(variance)))/2)


def probabilities(y,l,r,osc,free):
    """Bound the absolute-value event [l,r] for a positive static centre y."""
    def q(u):
        return tail(u,free.hi)
    if r is not None and y.lo>r.hi:
        return ZERO,q(y.lo-r.hi)
    if y.hi<l.lo:
        return ZERO,q(l.lo-y.hi)+q(l.lo+y.lo)
    if y.lo<l.hi or r is not None and y.hi>r.lo:
        return ZERO,ONE
    miss = tail(y.lo-l.hi,osc.hi)
    if r is not None:
        miss += tail(r.lo-y.hi,osc.hi)
    return lower(1-miss),ONE


def shots(rate,goal=TARGET):
    """Smallest integer certified by the Chernoff expression, capped at 1e6."""
    if rate.lo<=0:
        return None
    def accepted(n):
        return power(1-lower(rate),n).hi<goal.lo
    a,b = 0,1
    while not accepted(b):
        a,b = b,b*2
        if b>10**6:
            return None
    while b-a>1:
        c = (a+b)//2
        if accepted(c):
            b = c
        else:
            a = c
    return dict(count=b,error=fmt(power(1-lower(rate),b).hi))


def compare(items,z,n,threshold,sign):
    masses,omitted = items
    demand(sign in (-1,1) and n>=10**6, "test inputs")
    osc,free = variances(z,n)
    gain = I(S-GAIN.hi,S+GAIN.hi)
    a,b = GATE/gain,threshold/gain
    demand(0<a.lo<=a.hi<b.lo, "gate")
    wins = [(a,b),(b,None)]
    correct = wins[int(sign==1)]
    wrong = wins[int(sign==-1)]
    win,lose,skip = ZERO,omitted,omitted
    for y,w in masses:
        win += w*probabilities(y,*correct,osc,free)[0]
        lose += w*probabilities(y,*wrong,osc,free)[1]
        skip += w*(tail(y.lo-a.hi,free.hi) if y.lo>=a.hi else ONE)
    factor = quantum(1/z.b)
    lo,hi,idle = lower(win),upper(lose*factor),upper(skip*factor)
    demand(min(lo.lo,hi.lo,idle.lo)>0,"nonzero masses")
    rate = ZERO
    if lo.lo>hi.hi:
        rate = (lo.sqrt()-hi.sqrt())
        rate = lower(rate*rate/(lo+hi+idle))
    return dict(correct=fmt(lo.lo),wrong=fmt(hi.hi),idle=fmt(idle.hi),
                majority=fmt((lo/(lo+hi)).lo),rate=fmt(rate.lo),budget=shots(rate))


def scan(spec,p0,panels,sizes):
    z,m,v,trial,level,ref = reference(*spec,p0)
    rows = field_table(z,m,v,trial,level,panels)
    record = []
    for size in sizes:
        n = size*10**6
        masses = static(rows,z,m,v,n)
        detect = compare(masses,z,n,p0.sqrt(),ref["side"])
        a,b = (box(t) for t in ref["median_edges"])
        low = compare(masses,z,n,a,1)
        high = compare(masses,z,n,b,-1)
        row = dict(N=n,tail=fmt(masses[1].hi),sign=detect,lower=low,upper=high)
        if low["budget"] and high["budget"]:
            row["median_shots"] = max(low["budget"]["count"],high["budget"]["count"])
        record.append(row)
        print(ref["T"],size,detect["budget"] and detect["budget"]["count"],
              row.get("median_shots"),flush=True)
    return dict(**ref,panels=panels,cells=len(rows),sizes=record)


def classify(readings,platform):
    """Signs require a nonempty strict majority among above-gate readings."""
    p = F(platform)
    demand(p>F(".04")**2, "gate and comparison threshold")
    tally = 0
    for y in readings:
        sq = F(y)**2
        if sq>=F(".04")**2:
            tally += int(sq>p)-int(sq<p)
    return (tally>0)-(tally<0)


def run():
    files = [BASELINE,*inputs(TRACES,"strong",8)]
    origin = provenance(SOURCES,files)
    p0, = [box(x["P0"]) for x in verified(BASELINE)["rows"] if x["delta"][0]=="0.39"]
    demand(exp(pt("-32")).hi<2*pt("7e-15").lo, "tail rounding")
    records = []
    for trial in TRIALS:
        data = scan(trial,p0,32,NS)
        check = scan(trial,p0,16,(300,3000,10000,30000))
        demand(data["P"]==check["P"] and data["M_star"]==check["M_star"], "anchor")
        for c in check["sizes"]:
            v, = (q for q in data["sizes"] if q["N"]==c["N"])
            for event in ("sign","lower","upper"):
                demand(F(v[event]["majority"])>=F(c[event]["majority"])-F("1e-14"),
                       "refinement")
        records.append(dict(main=data,comparison=check))
    demand(origin==provenance(SOURCES,files), "source drift")
    return dict(**origin,passed=True,delta="0.39",P0=p0.pair(),gate=fmt(GATE.lo),
                gain_error=fmt(GAIN.hi),absolute_g_error=fmt(G_ERR.hi),
                one_sided_error=fmt(TARGET.hi),records=records,
                scope="Equilibrium quantum quadrature at listed finite N. Sufficient only.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    dst = cli.parse_args().output
    demand(not dst.exists(), "output exists")
    write(dst,run())
