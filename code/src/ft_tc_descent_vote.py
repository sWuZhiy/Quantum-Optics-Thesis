"""Calibrated, signed three-outcome votes for two finite quantum equilibrium states."""
import argparse
from functools import lru_cache
import math
from pathlib import Path

from ft_tc_descent_vote_modes import PI, MODES, KERNEL, BANDS, RUN, enhancement
from ft_tc_return_size import (I, S, ONE, ZERO, GAIN, TARGET, pt, fmt, power, exp, lower,
                               upper, box, verified, demand, provenance, write, quantum)

SOURCE = (*MODES,"descent_vote")
SPECTRA = RUN/"vote/modes.json"
D, LIMIT = 256, 12
PIVOT = pt(".03")


@lru_cache(maxsize=1)
def gaussian():
    """Upper tails of a standard normal and the free-bridge mixture, z>=0."""
    c = 1/(2*PI).sqrt()
    w = (PI/2).sqrt()
    table = []
    order = 256
    for j in range(D*LIMIT+1):
        z = ONE*j/D
        # Integral_0^z exp(-t*t/2) dt = z exp(-z*z/2) sum z^(2k)/(2k+1)!!.
        # Horner with integer endpoints. A geometric tail completes the last term.
        b = (2*order+3)*D*D
        demand(b>j*j,"normal series tail")
        a = S
        r = -(-S*b//(b-j*j))
        for k in range(order,0,-1):
            b = (2*k+1)*D*D
            a = S+j*j*a//b
            r = S-(-j*j*r//b)
        scale = exp(z*z/2)
        density = c/scale
        numerator = z*c*I(a,r)
        area = I(numerator.lo*S//scale.hi,-(-numerator.hi*S//scale.lo))
        q = ONE/2-area
        mix = w*(density-z*q)
        # Lower bounds for symmetric, truncated even moments.
        m2 = 1-2*(q+z*density)
        m4 = 3*m2-2*z*z*z*density
        table.append((q,mix,max(0,m2.lo),max(0,m4.lo)))
    demand(max(v.hi for v in table[-1][:2])<pt("1e-31").lo,"tail precision")
    for col in (0,1):
        demand(all(a[col].lo>=b[col].hi for a,b in zip(table,table[1:])),
               "decreasing normal tails")
    return table


def survival(z,kind):
    """Standardized argument in units 1/S, kind 0=normal or 1=bridge."""
    if z<0:
        return 1-survival(-z,kind)
    table = gaussian()
    j,rem = divmod(z*D,S)
    if j>=len(table)-1:
        return I(0,table[-1][kind].hi)
    return I(table[j+bool(rem)][kind].lo,table[j][kind].hi)


def window(y,l,r,sigma,kind):
    """Probability that |y + noise| belongs to [l,r] for uncertain edges."""
    span = LIMIT*sigma.hi
    err = 2*gaussian()[-1][kind].hi
    if y.hi+span<=l.lo or (r is not None and y.lo>=r.hi+span):
        return I(0,err)
    if y.lo>=l.hi+span and (r is None or y.hi+span<=r.lo):
        return I(S-err,S)

    def q(v):
        a = v/sigma
        return I(survival(a.hi,kind).lo,survival(a.lo,kind).hi)
    a = q(l-y)+q(l+y)
    if r is not None:
        a -= q(r-y)+q(r+y)
    return I(max(0,a.lo),min(S,a.hi))


def paired(y,l,r,sigma,half_drift):
    """Nonnegative extra lower term from pairing opposite oscillator draws."""
    distance = (y-l).lo
    if r is not None:
        distance = min(distance,(r-y).lo)
    if distance<=0:
        return ZERO
    k = min(LIMIT*D,distance*D//sigma.hi)
    _,_,second,fourth = gaussian()[k]
    return half_drift*I(second)+half_drift*half_drift*I(fourth)/6


def read(path=KERNEL,modes=SPECTRA):
    data = verified(path)
    spec = verified(modes)
    demand(data["passed"] and spec["passed"],"unverified data")
    rows = {}
    for r,q in zip(data["records"],spec["rows"],strict=True):
        t = r["ref"]["T"]
        demand(t==q["T"] and r["cap"]==spec["cap"] and len(q["bands"])==BANDS,
               "spectral grid")
        rows[t] = r,q
    demand(set(rows)=={".125",".195",".15"},"temperatures")
    return rows,box(data["P0"])


@lru_cache(maxsize=64)
def factors(t,g,minima):
    output = []
    for m1,m3 in minima:
        a,b = enhancement(pt(t),pt(g),pt(m1),pt(m3))
        output.append((lower(a),lower(b)))
    return output


def prepare(record,n,error,coarse=1,enhance=True):
    """Common multiplicative tilt about PIVOT cancels from each score ratio."""
    row,control = record
    ref = row["ref"]
    t = pt(ref["T"])
    b = 1/t
    demand(n>=10001 and exp(b*pt(".4")).hi<100*S and 99**100*2<100**100
           and 100*10**20<2**100,"spin contraction")
    g = pt(ref["g_set"])+I(-error.hi,error.hi)
    star = box(ref["g_star"])
    demand(0<g.lo<=star.lo<=star.hi<=g.hi,"allowed coupling")
    m = 1/(16*g*g)
    s = upper(box(ref["M_star"]))
    v = m.sqrt()
    scale = quantum(t)
    bands = tuple((q["m1"],q["m3"]) for q in control["bands"])
    modes = factors(ref["T"],fmt(g.lo),bands) if enhance else [(ONE,ZERO)]*BANDS
    H = pt(row["cap"])
    gap = pt(row["gap"])
    k = n*b*lower(gap+m-s)
    demand(k.lo>0,"nondecaying tail")
    tail = upper(exp(n*b*upper(m-s)*PIVOT-k*H*H)/(2*k*H))
    cells = row["values"]
    count,unit = row["n"],row["unit"]
    demand(count==len(cells) and count%(coarse*BANDS)==0 and S%unit==0 and
           H.hi%count==0 and H.lo==H.hi,"cell grid")
    step = H.hi//count
    rows = []
    for i in range(0,count,coarse):
        h = I(i*step,(i+coarse)*step)
        if coarse==1:
            a,c = cells[i]
        else:
            pack = cells[i:i+coarse]
            a,c = min(x for x,y in pack),max(y for x,y in pack)
        base = I(a*(S//unit),c*(S//unit))
        action = n*(base+b*(m-s)*(h*h-PIVOT))
        weight = exp(-action)*I(coarse*step)
        rows.append((h*v,weight,*modes[i*BANDS//count]))
    z = exp(-b)
    osc = (((1+z)/(1-z)-2*t)/(4*n)).sqrt()
    bridge = (b/(8*n)).sqrt()
    demand(0<osc.lo<=osc.hi<=bridge.hi,"Gaussian scales")
    return rows,tail,osc,bridge,scale


def windows(a,b,c,p0):
    l,r,v = map(pt,(a,b,c))
    base = p0.sqrt()
    demand(0<l.lo<r.lo<base.lo<=base.hi<v.lo,"gates relative to baseline")
    return (l,r),(v,None)


def classify(samples,a,b,c,rho):
    """Input values and negative weight are decimal strings, outputs -1,0,+1."""
    l,r,v,w = map(pt,(a,b,c,rho))
    demand(0<l.lo<r.lo<v.lo and w.lo>0,"vote parameters")
    score = 0
    for value in samples:
        x = pt(value).mag()
        score += S*int(x>=v.lo)-w.lo*int(l.lo<=x<=r.lo)
    return (score>0)-(score<0)


def evidence(prepared,gates,side):
    demand(side in (-1,1),"orientation")
    rows,tail,osc,bridge,scale = prepared
    win,lose = gates[::-1] if side>0 else gates
    gain = I(S-GAIN.hi,S+GAIN.hi)
    def shift(w):
        return w[0]/gain,None if w[1] is None else w[1]/gain
    win,lose = shift(win),shift(lose)
    demand(all(v[1] is None or v[0].hi<v[1].lo for v in (win,lose)),"gates")
    l,u,c = ZERO,tail,tail
    for y,weight,boost,drift in rows:
        ideal = lower(window(y,*win,osc,0))
        extra = paired(y,*win,osc,drift)
        l += weight*(boost*ideal+extra)
        u += weight*upper(window(y,*lose,bridge,1))
        c += weight*(1-lower(window(y,*win,bridge,1)))
    l,u,c = lower(l),upper(u*scale),upper(c*scale)
    demand(0<l.lo and 0<u.hi<=c.hi,"nonzero masses")
    return dict(l=fmt(l.lo),u=fmt(u.hi),other=fmt(c.hi),tail=fmt(tail.hi),
                boost=[fmt(min(row[j].lo for row in rows)) for j in (2,3)])


def budget(rate):
    if rate.lo<=0:
        return None
    def bound(m):
        return power(1-lower(rate),m).hi
    left,right = 0,1
    while bound(right)>=TARGET.lo:
        left,right = right,2*right
        demand(right<2**60,"budget overflow")
    while right-left>1:
        j = (left+right)//2
        if bound(j)<TARGET.lo:
            right = j
        else:
            left = j
    return dict(count=right,error=fmt(bound(right)))


def evaluate(ev,side,rho):
    l,u,c = (pt(ev[k]) for k in ("l","u","other"))
    w = pt(rho)
    demand(side in (-1,1) and w.lo>0,"score")
    p,q = (ONE,w) if side>0 else (w,ONE)
    margin = lower(l*p-u*q)
    rate,theta = ZERO,ZERO
    if margin.lo>0:
        # Binary logarithms only propose. The actual rate uses directed endpoints.
        theta = pt(format(math.log((l*p).lo/(u*q).hi)/((p+q).hi/S),".12g"))
        demand(theta.lo>=0,"tilt")
        diff = l*(1-exp(-p*theta))-u*(exp(q*theta)-1)
        rate = lower(diff/(l+c))
    return dict(margin=fmt(margin.lo),theta=fmt(theta.lo),rate=fmt(rate.lo),
                budget=budget(rate))


def propose(two):
    """Search equal single-shot Chernoff rates. Feasibility is rechecked exactly."""
    first,second = [(float(v["l"]),float(v["u"]),float(v["other"])) for v in two]
    def rate(vals,p,q):
        l,u,c = vals
        t = math.log(l*p/(u*q))/(p+q)
        return (-l*math.expm1(-p*t)-u*math.expm1(q*t))/(l+c)
    a,b = second[1]/second[0],first[0]/first[1]
    if a>b:
        return format(math.sqrt(a*b),".7g")
    for _ in range(36):
        v = math.sqrt(a*b)
        if rate(first,1,v)>rate(second,v,1):
            a = v
        else:
            b = v
    return format(a,".7g")


# N in thousands. Only a, b, c and rho enter the detector. An empty weight
# requests automatic balancing, and a zero spectral flag keeps the older lower bound.
MAIN = (".045",".066",".10323")
WIDE = (".0495",".08",".10323")
CASES = (
    ("plain-270",270,(".0495",".056",".10323"),"1e-10","1",1),
    ("plain-280",280,(".0495",".0558",".10323"),"1e-10","1",1),
    ("plain-300",300,(".0495",".0555",".10323"),"1e-10","1",1),
    ("bare-300",300,MAIN,"1e-10","",0),
    ("bare-400",400,MAIN,"1e-10","",0),
    *((f"pair-{k}",k,MAIN,"1e-10","",1) for k in (250,260,270,300,400,600,700)),
    *((f"tail-{k}",k,(*MAIN[:2],c),"1e-10","",1) for k,c in
      ((65,".174"),(70,".17"),(80,".157"),(100,".146"),(150,".132"),(200,".124"))),
    ("error-400",400,MAIN,"1e-6","",1),
    ("error-600",600,MAIN,"5e-6","",1),
    ("error-600-wide",600,MAIN,"1e-5","",1),
    ("error-700",700,WIDE,"1e-5","",1),
    ("error-800",800,WIDE,"1e-5","",1),
    ("error-1000",1000,WIDE,"1e-5","",1),
    ("error-tail-600",600,(".0495",".076",".112"),"1e-5","",1),
    ("error-tail-500",500,(".0495",".076",".124"),"1.5e-5","",1),
    ("error-tail-500-wide",500,(".07",".09",".135"),"2e-5","",1),
)
RECHECK = {"plain-270","pair-260","pair-300","pair-400","tail-70","tail-100",
           "error-600","error-700","error-1000","error-tail-500-wide"}
TARGETS = ((".125",1),(".195",-1))


def pair(two,rho):
    stats = [evaluate(ev,side,rho) for ev,(_,side) in zip(two,TARGETS,strict=True)]
    counts = [s["budget"] for s in stats]
    d = dict(rho=rho,stats=stats,certified=all(counts))
    if d["certified"]:
        d["shots"] = [q["count"] for q in counts]
        d["joint_error"] = fmt(sum(pt(q["error"]).hi for q in counts))
    return d


def run():
    files = [KERNEL,SPECTRA]
    info = provenance(SOURCE,files)
    data,p0 = read()
    result = {}
    for tag,size,params,err,weight,dynamic in CASES:
        n = 1000*size
        gates = windows(*params,p0)

        def masses(coarse):
            return [evidence(prepare(data[t],n,pt(err),coarse,bool(dynamic)),gates,side)
                    for t,side in TARGETS]

        fine = masses(1)
        rho = weight or propose(fine)
        check = pair(fine,rho)
        slack = []
        for t,side in TARGETS:
            ref = data[t][0]["ref"]
            demand((box(ref["P"])-p0).sign()==side,"sign control")
            amp = box(ref["P"]).sqrt()*I(S-GAIN.hi,S+GAIN.hi)
            slack.append(fmt((amp-gates[1][0]).lo if side>0 else
                             min((amp-gates[0][0]).lo,(gates[0][1]-amp).lo)))
        row = dict(N=n,gates=params,g_error=err,enhanced=bool(dynamic),
                   ideal_slack=slack,retains_both=all(pt(x).lo>0 for x in slack),
                   evidence=fine,**check)
        if tag in RECHECK:
            coarse = masses(2)
            row["coarse"] = dict(evidence=coarse,**pair(coarse,rho))
            for a,b in zip(coarse,fine,strict=True):
                demand(pt(a["l"]).lo<=pt(b["l"]).lo and
                       pt(a["u"]).hi>=pt(b["u"]).hi and
                       pt(a["other"]).hi>=pt(b["other"]).hi,"mass refinement")
        if tag in ("error-400","error-600","error-600-wide"):
            prior = result[f"pair-{size}"]
            demand(prior["gates"]==params,"unmatched nominal control")
            row["frozen"] = pair(fine,prior["rho"])
        result[tag] = row
        print(tag,rho,row.get("shots"),flush=True)

    # Direct negative thermal control. Test whether the same device instead
    # selects a positive score. No score retuning or choice of temperature input.
    ref = data[".15"][0]["ref"]
    demand((box(ref["P"])-p0).hi<0,"holdout sign")
    device = result["pair-400"]
    out = evidence(prepare(data[".15"],device["N"],pt(device["g_error"])),
                   windows(*device["gates"],p0),1)
    danger = evaluate(out,1,device["rho"])
    demand(device["certified"] and danger["budget"],"false positive control")
    count = max(*device["shots"],danger["budget"]["count"])
    causes = [*device["stats"],danger]
    errs = [power(1-pt(d["rate"]),count).hi for d in causes]
    control = dict(T=".15",device="pair-400",evidence=out,positive=danger,
                   equal_budget=count,failure=list(map(fmt,errs)),union=fmt(sum(errs)))
    demand(info==provenance(SOURCE,files),"input drift")
    return dict(**info,passed=True,threads=1,delta=".38",gain_error=fmt(GAIN.hi),
                targets=TARGETS,single_error=fmt(TARGET.lo),normal_step=1/D,
                normal_limit=LIMIT,pivot=fmt(PIVOT.lo),positive_modes=48,
                cases=result,negative_control=control,
                scope="Two calibrated coexistence controls. No blind sign or location estimate.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    path = p.parse_args().output
    demand(not path.exists(),"output exists")
    write(path,run())
