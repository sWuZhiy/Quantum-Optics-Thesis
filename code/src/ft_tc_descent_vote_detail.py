"""Refine the cold reference and the positive-control gated-median integral."""
import argparse
from functools import lru_cache
from math import lcm
from pathlib import Path

from ft_tc_descent_vote_field import (BASE, F, Fredholm, TRACES, make_kernel, inputs,
                                      H, I, S, pt, exp, upper, box, fmt, demand, write,
                                      verified, provenance)
from ft_tc_descent_size_low import (count, basis, STOP, interval, no_root, determinant)
from ft_tc_descent_vote import (prepare, read, evidence, evaluate, PIVOT, RUN, KERNEL,
                                SPECTRA)
from ft_tc_descent_vote_transfer import CODE, ERROR, count as samples

VERSION = (*CODE,"descent_vote_detail")
TRANSFER = RUN/"vote/transfer.json"
SPLIT = 16
CENTER = pt(".0502")


def cold(old):
    """Inertia at one h gives a lower price, and the eight-site ring localizes x."""
    h,d,x = F(".22404138"),F(".38"),F(".050194541")
    a = F(-95721044019735,10**15)
    b = F(-106356715577482,10**15)
    demand(count(9,d,h*h,a,True)==0 and count(10,d,h*h,b,True)==1,"cold trial")
    m = F(((a-b)*10**14//(h*h))-1,10**14)
    low,high = map(F,old["M"])
    demand(low<m<high and high-low==F("1e-8"),"cold improvement")
    n = 8
    threshold = -n*m
    den = lcm(10,d.denominator,threshold.denominator)

    @lru_cache(maxsize=None)
    def val(z):
        return determinant(n,d,z,z*threshold,den,True,False)

    for digits in (4,5,7,10,15):
        width = F(digits,10**6)
        checks = []
        try:
            for l,r in [(0,x-width),(x+width,STOP)]:
                test = (l+r)/2
                demand(count(n,d,test,test*threshold,True)==0,"cold inertia")
                checks.append(no_root(len(basis(n,True)),l,r,val))
            break
        except ArithmeticError:
            if digits==15:
                raise
    band = I(interval((x-width)*m).lo,interval((x+width)*high).hi)
    previous = box(old["P0"])
    demand(previous.lo<band.lo<band.hi<previous.hi,"narrower P0")
    return dict(h=str(h),E9=str(a),E10=str(b),m_lower=str(m),x=str(x),width=str(width),
                checks=checks,P0=band.pair())


def patches(record):
    """Subdivide low-action cells, intersecting with the prior outward enclosures."""
    row,_ = record
    t = row["ref"]["T"]
    z = Fredholm(TRACES,".38",t,"strong",8,0)
    m = upper(box(row["ref"]["M_star"]))
    f = make_kernel(z,m,pt(row["ref"]["x_trial"]))
    size = H.lo//row["n"]
    delta = size//SPLIT
    demand(delta*SPLIT==size and size*row["n"]==H.lo,"patch grid")
    out = {}
    scale = S//row["unit"]
    for j,(l,r) in enumerate(row["values"]):
        if l*scale>pt("1e-8").hi:
            continue
        sub = []
        for k in range(SPLIT):
            a = size*j+delta*k
            h = I(a,a+delta)
            b = f(h*h)
            sub.append((h,I(max(l*scale,b.lo),min(r*scale,b.hi))))
        out[j] = sub
    return out


def replay(record,n,subcells,merge,error=ERROR):
    rows,tail,osc,bridge,scale = prepare(record,n,error)
    ref = record[0]["ref"]
    beta = 1/pt(ref["T"])
    g = pt(ref["g_set"])+I(-error.hi,error.hi)
    m = 1/(16*g*g)
    s = upper(box(ref["M_star"]))
    factor = exp(n*beta*(m-s)*(CENTER-PIVOT))
    out = []
    for j,row in enumerate(rows):
        if j not in subcells:
            out.append((row[0],row[1]*factor,*row[2:]))
            continue
        sub = subcells[j]
        for i in range(0,SPLIT,merge):
            packet = sub[i:i+merge]
            h = I(packet[0][0].lo,packet[-1][0].hi)
            b = I(min(q.lo for y,q in packet),max(q.hi for y,q in packet))
            action = n*(b+beta*(m-s)*(h*h-CENTER))
            weight = I(h.hi-h.lo)*exp(-action)
            out.append((h*m.sqrt(),weight,*row[2:]))
    return out,upper(tail*factor),osc,bridge,scale


def assess(measured,band,side):
    threshold = band.sqrt()
    gates = ((pt(".04"),threshold),(threshold,None))
    result = evidence(measured,gates,side)
    checks = evaluate(result,side,"1")
    checks["budget"] = samples(pt(checks["rate"]))
    return dict(evidence=result,**checks)


def run():
    files = [BASE,KERNEL,SPECTRA,TRANSFER,*inputs(TRACES,"strong",8)]
    info = provenance(VERSION,files)
    reference = cold(verified(BASE)["cold"])
    print("new P0",reference["P0"],flush=True)
    data,old = read()
    fresh = box(reference["P0"])
    other = verified(TRANSFER)
    demand(other["passed"] and other["P0"]==old.pair(),"median control")
    patches125 = patches(data[".125"])
    trials = []
    for millions in (950,1000,1200,1400,1600,2000):
        n = millions*10**6
        for merge in (2,1):
            measured = replay(data[".125"],n,patches125,merge)
            output = dict(N=n,split=SPLIT//merge,old=assess(measured,old,1),
                          refined=assess(measured,fresh,1))
            trials.append(output)
            print(n,output["split"],[output[k]["budget"] and output[k]["budget"]["count"]
                                     for k in ("old","refined")],flush=True)
    common = []
    for millions,e in ((1000,"1e-10"),(1000,"1e-9"),(1200,"1e-10"),
                       (1200,"1e-8"),(1600,"1e-8")):
        n = millions*10**6
        first = assess(replay(data[".125"],n,patches125,1,pt(e)),fresh,1)
        states = [first]+[assess(prepare(data[t],n,pt(e)),fresh,-1)
                         for t in (".15",".195")]
        record = dict(N=n,g_error=e,states=states)
        if all(d["budget"] for d in states):
            record["shots"] = [d["budget"]["count"] for d in states]
            record["union"] = fmt(sum(pt(d["budget"]["error"]).hi for d in states))
        common.append(record)
        print("common",n,e,record.get("shots"),flush=True)
    demand(info==provenance(VERSION,files),"input drift")
    return dict(**info,passed=True,threads=1,cold=reference,patches=len(patches125),
                gate=".04",T=".125",pivot=fmt(CENTER.lo),g_error=fmt(ERROR.lo),
                trials=trials,common=common,order=[".125",".15",".195"],
                scope="Direct gated medians on the three controls with the same readout.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    path = p.parse_args().output
    demand(not path.exists(),"output exists")
    write(path,run())
