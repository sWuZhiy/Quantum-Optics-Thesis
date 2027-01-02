"""A symmetric undecided band for the finite-ring sign test."""
import argparse
from pathlib import Path
from ft_tc_return_size import (SOURCES, ROOT, S, pt, I, ONE, ZERO, GATE, GAIN, BASELINE,
    fmt, box, demand, quantum, upper, lower, TRIALS, TRACES, inputs,
    field_table, static, reference, variances, probabilities, shots, verified,
    provenance, write)

QUANTUM = ROOT/"results/runs/2027-01-02-ft-tc-return/size/quantum.json"
SETTINGS = ((500,20),(600,20),(800,16),(1000,12),(1500,8),(2000,8))


def classify(readings,platform,pad):
    """Inputs are signed amplitude readings and the baseline intensity."""
    center = pt(platform).sqrt()
    radius = pt(pad)
    demand(0<radius.lo and (center-radius).lo>GATE.hi,"separate gates")
    count = 0
    for y in readings:
        v = pt(y).mag()
        if v>=(center+radius).hi:
            count += 1
        elif GATE.hi<=v<=(center-radius).lo:
            count -= 1
    return (count>0)-(count<0)


def certify(z,rough,p0,n,pad,side):
    cells,extra = rough
    gain = I(S-GAIN.hi,S+GAIN.hi)
    a,b,c = GATE/gain,(p0.sqrt()-pad)/gain,(p0.sqrt()+pad)/gain
    demand(0<a.lo<=a.hi<b.lo<=b.hi<c.lo and side in (-1,1),"symmetric gates")
    osc,free = variances(z,n)
    plus,minus = (c,None),(a,b)
    yes,no = (plus,minus) if side==1 else (minus,plus)
    ok,bad,total = ZERO,extra,extra
    for y,w in cells:
        ok += w*probabilities(y,*yes,osc,free)[0]
        bad += w*probabilities(y,*no,osc,free)[1]
        total += w
    scale = quantum(1/z.b)
    l,u,bound = lower(ok),upper(scale*bad),upper(scale*total)
    demand(0<min(l.lo,u.lo) and max(u.lo,l.lo)<=bound.lo, "mass range")
    # All nonvoting outcomes are charged to the normalization.
    gap = l.sqrt()-u.sqrt()
    rate = ZERO if gap.lo<=0 else lower(gap*gap/bound)
    return dict(N=n,pad=fmt(pad.lo),correct=fmt(l.lo),wrong=fmt(u.hi),
                total=fmt(bound.hi),majority=fmt((l/(l+u)).lo),budget=shots(rate),
                rate=fmt(rate.lo))


def run():
    files = [BASELINE,QUANTUM,*inputs(TRACES,"strong",8)]
    src = (*SOURCES,"return_size_guard")
    info = provenance(src,files)
    prior = verified(QUANTUM)
    demand(prior["passed"] and prior["delta"]=="0.39" and
           prior["gain_error"]==fmt(GAIN.lo),"protocol")
    p0 = box(prior["P0"])
    out = []
    for spec in TRIALS:
        z,m,v,x,level,ref = reference(*spec,p0)
        a, = [s["main"] for s in prior["records"] if s["main"]["T"]==spec[0]]
        demand(all(a[k]==y for k,y in ref.items()),"same anchor")
        grid = field_table(z,m,v,x,level,32)
        records = []
        for size,width in SETTINGS:
            n = size*10**6
            entry = certify(z,static(grid,z,m,v,n),p0,n,ONE*width/10000,spec[3])
            print(spec[0],size,width,entry["budget"] and entry["budget"]["count"],flush=True)
            records.append(entry)
        out.append(dict(T=spec[0],settings=records))
    demand(info==provenance(src,files),"source drift")
    return dict(**info,passed=True,records=out,delta=prior["delta"],P0=prior["P0"],
                scope="Sign votes with a second abstention region. Not a median or an N minimum.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    path = parser.parse_args().output
    demand(not path.exists(),"output exists")
    write(path,run())
