"""Signed votes beyond two calibrated thresholds with quantum path comparisons."""
import argparse
from pathlib import Path

from ft_tc_return_size import (SOURCES, BASELINE, ROOT, G_ERR, GAIN, TARGET, TRIALS, TRACES,
    I, S, pt, ONE, ZERO, box, fmt, upper, lower, inputs, probabilities, variances, shots,
    exp, quantum, field_table, static, reference, provenance, write, demand, verified)

ORIGINAL = ROOT/"results/runs/2027-01-02-ft-tc-return/size/quantum.json"
HOT = (".17",".014839292",".545019435517",-1)
CODE = (*SOURCES,"descent_size")
GATE = pt(".04")
WARM = (".174",".012068307",".544956070171",-1)
TOP = (".178",".008883102",".544886929096",-1)
# Second temperature, millions of spins, two amplitude guards in 1e-4.
# The label describes whether the analysis targets a control or a new protocol.
DESIGNS = (
    ("baseline",".15",500,20,20),
    ("baseline",".15",150,20,20),
    ("tails",".15",50,107,45),
    ("paired",".15",150,27,1),
    ("paired",".15",180,27,1),
    ("paired",".15",200,27,1),
    ("paired",".15",300,27,1),
    ("paired",".17",40,170,6),
    ("paired",".17",50,165,5),
    ("paired",".174",20,224,6),
    ("paired",".174",30,220,5),
    ("paired",".178",8,296,4),
    ("paired",".178",9,296,4),
    ("paired",".178",10,296,6),
    ("paired",".178",15,290,4),
    ("paired",".178",20,280,4),
    ("paired",".178",30,270,4),
    ("paired",".178",20,224,6),
)



def thresholds(p0,minus,plus):
    """The two abstention widths are amplitudes in units of 0.0001."""
    b = p0.sqrt()
    lo = b-ONE*minus/10000
    demand(GATE.hi<lo.lo<=lo.hi<b.lo,"negative window")
    hi = b+ONE*plus/10000
    demand(b.hi<hi.lo,"positive window")
    return lo,hi


def classify(observations,platform,minus,plus):
    """No temperature, delta or target sign enters the vote."""
    l,u = thresholds(pt(platform),minus,plus)
    total = 0
    for value in observations:
        v = pt(value).mag()
        if GATE.hi<=v<=l.lo:
            total -= 1
        elif v>=u.hi:
            total += 1
    return (total>0)-(total<0)


def certify(z,masses,n,p0,minus,plus,side):
    """Return the rate bound for one temperature and a common two-window device."""
    demand(side in (-1,1) and n>=10**6,"sample regime")
    centers,omitted = masses
    l,u = thresholds(p0,minus,plus)
    gain = ONE+I(-GAIN.hi,GAIN.hi)
    a,b,c = GATE/gain,l/gain,u/gain
    demand(0<a.lo<=a.hi<b.lo<=b.hi<c.lo,"readout windows")
    osc,free = variances(z,n)
    yes,no = ((c,None),(a,b)) if side>0 else ((a,b),(c,None))
    win,lose,both = ZERO,omitted,omitted
    for y,w in centers:
        win += w*probabilities(y,*yes,osc,free)[0]
        lose += w*probabilities(y,*no,osc,free)[1]
        both += w
    scale = quantum(1/z.b)
    ok,bad,total = lower(win),upper(lose*scale),upper(both*scale)
    demand(0<min(ok.lo,bad.lo) and max(ok.hi,bad.hi)<=total.lo,"masses")
    diff = ok.sqrt()-bad.sqrt()
    rate = lower(diff*diff/total) if diff.lo>0 else ZERO
    return dict(N=n,minus=minus,plus=plus,edges=[l.pair(),u.pair()],correct=fmt(ok.lo),
                wrong=fmt(bad.hi),total=fmt(total.hi),majority=fmt((ok/(ok+bad)).lo),
                rate=fmt(rate.lo),budget=shots(rate),tail=fmt(omitted.hi))


def panel_count(size):
    return 128 if size<=10 else 64


def scan(spec,q,p0):
    z,m,v,x,level,ref = reference(*spec,p0)
    t,_,_,side = spec
    if spec in TRIALS:
        old, = [s["main"] for s in q["records"] if s["main"]["T"]==t]
        demand(all(old[k]==val for k,val in ref.items()),"anchor drift")
    gain = ONE+I(-GAIN.hi,GAIN.hi)
    ideal = gain*box(ref["P"]).sqrt()
    marks = {}
    tasks = {}
    for i,(_,late,size,minus,plus) in enumerate(DESIGNS):
        if t not in (".125",late):
            continue
        lo,hi = thresholds(p0,minus,plus)
        slack = ideal-hi if side==1 else I(min((ideal-GATE).lo,(lo-ideal).lo))
        marks[str(i)] = dict(ideal_slack=fmt(slack.lo))
        for tag,k in (("fine",panel_count(size)),("coarse",panel_count(size)//2)):
            tasks.setdefault((k,size),[]).append((i,minus,plus,tag))
    active = None
    for (k,size),group in sorted(tasks.items()):
        if k!=active:
            grid = field_table(z,m,v,x,level,k)
            active = k
        n = size*10**6
        masses = static(grid,z,m,v,n)
        for i,minus,plus,tag in group:
            r = certify(z,masses,n,p0,minus,plus,side)
            r.update(panels=k,cells=len(grid))
            marks[str(i)][tag] = r
            if tag=="fine":
                print(t,size,i,round(float(r["majority"]),5),
                      r["budget"] and r["budget"]["count"],flush=True)
    for row in marks.values():
        demand(pt(row["fine"]["majority"]).lo>=pt(row["coarse"]["majority"]).lo
               -pt("1e-14").hi,"refinement")
    return dict(reference=ref,ideal=ideal.pair(),votes=marks)


def combine(records):
    rows = []
    for i,(protocol,t,size,m,p) in enumerate(DESIGNS):
        a,b = [records[k]["votes"][str(i)] for k in (".125",t)]
        v = [a["fine"],b["fine"]]
        demand(v[0]["edges"]==v[1]["edges"],"common detector")
        retain = min(pt(s["ideal_slack"]).lo for s in (a,b))>0
        demand(protocol!="paired" or retain,"missed noiseless target")
        ok = all(s["budget"] for s in v)
        row = dict(index=i,protocol=protocol,second=t,N=size*10**6,minus=m,plus=p,
                   retains_both=retain,certified=ok)
        if ok:
            row["shots"] = [s["budget"]["count"] for s in v]
            row["error"] = fmt(sum(pt(s["budget"]["error"]).hi for s in v))
        rows.append(row)
    return rows


def run():
    files = [BASELINE,ORIGINAL,*inputs(TRACES,"strong",8)]
    info = provenance(CODE,files)
    q = verified(ORIGINAL)
    demand(q["passed"] and q["delta"]=="0.39" and q["gate"]==fmt(GATE.lo) and
           q["gain_error"]==fmt(GAIN.lo) and q["absolute_g_error"]==fmt(G_ERR.lo)
           and q["one_sided_error"]==fmt(TARGET.lo),"calibration")
    demand(exp(pt("-32")).hi<2*pt("7e-15").lo,"Gaussian tail rounding")
    p0 = box(q["P0"])
    demand(p0.lo<pt(".005337733").lo<p0.hi,"example threshold")
    records = {s[0]:scan(s,q,p0) for s in (*TRIALS,HOT,WARM,TOP)}
    rows = combine(records)
    demand(info==provenance(CODE,files),"input drift")
    return dict(**info,passed=True,delta=q["delta"],P0=q["P0"],gate=q["gate"],
                gain_error=q["gain_error"],absolute_g_error=q["absolute_g_error"],
                one_sided_error=q["one_sided_error"],first=".125",records=records,
                designs=rows,units="Widths in 1e-4 of the absolute quadrature.",
                scope="Calibrated sign votes on two specified states, not a median or N minimum.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    path = cli.parse_args().output
    demand(not path.exists(),"output exists")
    write(path,run())
