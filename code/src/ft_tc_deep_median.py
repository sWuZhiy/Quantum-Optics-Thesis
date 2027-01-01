"""A two-bin conditional median for the jump, with finite-quantum guarantees."""
import argparse
from math import comb, isfinite
from pathlib import Path
from statistics import median

from ft_tc_deep_series import Long, CODE
from ft_tc_enclosure import I, S, ONE, ZERO, fmt
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, box, pm, power, provenance
from ft_tc_upper_join import verified


CUT = point(".005")
GAIN = point(".0002")
BUFFER = point(".0001")
MIN_N = 3*10**14
GRID = 10**12
HITS = 31
BAD = ONE/10
TARGETS = (".01",".02",".05")
SOURCES = (*CODE,"deep_median")


def recover(samples, hits=HITS):
    """Raw measurements of (a+a†)/(2 sqrt N). Require both populations."""
    if type(hits) is not int or hits<1 or hits%2==0:
        raise ValueError("an odd positive hit count is required")
    groups = [[],[]]
    for phi in samples:
        if not isfinite(phi):
            raise ValueError("invalid reading")
        group = groups[int(abs(phi)>.005)]
        if len(group)<hits:
            group.append(phi*phi)
        if all(len(v)==hits for v in groups):
            return median(groups[1])-median(groups[0])
    return None


def setup(c,z,detuned):
    t,g,x,p = [box(z[k]) for k in ("T","g","x","P")]
    # Deviations in actual controls from the exact point (both scale as 1/N).
    ct,cg = (10000,10) if detuned else (0,0)
    actual = t+pm(ct*ONE/MIN_N)
    xi = ONE+pm(cg*ONE/(MIN_N*g))
    demand(actual.lo>=S//10 and actual.hi<14*S//100,"domain")
    rng = I(0,c.cut.hi)
    section = c.at(t)
    curv = -section.val(rng,2)
    rt = I(c.at(actual).val(rng,0,1).mag())
    rates = curv*power(x,3)/(2*actual)
    k,K = I(rates.lo),I(rates.hi)
    d = I(((p*(xi+1)*cg/(g*xi*xi)+x*rt*ct)/actual).hi)
    peff = p/(xi*xi)
    factor = (ONE+pm(GAIN))/xi
    scale = factor*factor
    zcut = CUT/(factor*p.sqrt())
    demand(k.lo>0 and d.hi<S and 103*x.hi<100*c.cut.lo and
           not section.val(x,1).sign() and not (section.val(x)-ONE/(16*g*g)).sign() and
           not (p-x/(16*g*g)).sign(),"equal wells")
    demand((zcut-BUFFER).lo>=point(".45").hi and (zcut+BUFFER).hi<=point(".62").lo,
           "uniform split")
    a = MIN_N*k-d
    smearing = 4*actual*peff*BUFFER*BUFFER
    demand(a.lo>500*S and 100*(MIN_N*K).hi<105*a.lo and
           MIN_N*smearing.lo>64*S and actual.hi<S//2,"uniform N")
    gt_loss = I(((1/(2*actual)+2*d).exp()*(1+point("1e-20"))).hi)
    total = 8*gt_loss
    leak = 2*power(point("-16").exp(),4)*total
    floor = I((point(".4")*(-ONE/4-2*d).exp()-leak).lo)
    demand(floor.lo>0,"nonempty groups")
    return dict(k=k,K=K,d=d,gt_loss=gt_loss,total=total,leak=leak,floor=floor,
                probability=I((floor/total).lo),scale=scale,cut=zcut,
                temperature_budget=ct*ONE,coupling_budget=cg*ONE)


def failures(n,u,tol):
    """Bound conditional tails from the smeared diagonal kernel, both signs."""
    demand(n>=MIN_N and point(".01").hi<=tol.lo<=tol.hi<=point(".05").lo,"size and target")
    a = n*u["k"]-u["d"]
    ec,es = tol/20,tol*89/100
    result = I((ONE-ec-es).lo,(ONE+es).hi)*u["scale"]
    demand(I((result-1).mag()).hi<tol.lo,"gain and jump budget")

    def tail(k,z):
        exponent = a*k*z*z
        demand(z.lo>0 and exponent.lo>0,"Gaussian threshold")
        # Two half-lines after multiplying by sqrt(a). sqrt(pi) < 1.78.
        return point("1.78")*(-I(min(32*S,exponent.lo))).exp()/k.sqrt()
    left = (1-es).sqrt()-BUFFER
    right = (1+es).sqrt()+BUFFER
    demand(left.lo>point(".9").hi and right.hi<(2*ONE).sqrt().lo,"lobes")
    central = tail(point(".36"),ec.sqrt()-BUFFER)
    side = (tail(point(".42"),point(".1"))+
            tail(point("2.9"),1-(1-es).sqrt()-BUFFER)+
            tail(4*ONE,(1+es).sqrt()-1-BUFFER)+tail(ONE,ONE))
    def rate(q):
        return I(((u["gt_loss"]*q+u["leak"])/u["floor"]).hi)
    return dict(normal=rate(central),ordered=rate(side),relative_range=result)


def certify(u,tol):
    def ok(j):
        a = failures(j*GRID,u,tol)
        return max(a[k].hi for k in ("normal","ordered"))<=BAD.lo
    lo,hi = (MIN_N-1)//GRID,10**19//GRID
    demand(ok(hi),"upper bracket")
    while lo+1<hi:
        j = (lo+hi)//2
        if ok(j):
            hi = j
        else:
            lo = j
    n = hi*GRID
    return dict(N=n,T_tol=fmt((u["temperature_budget"]/n).lo),
                g_tol=fmt((u["coupling_budget"]/n).lo),**pair(failures(n,u,tol)))


def sampling(floor):
    # Two groups per setting, two settings per field, both fields.
    shots = -(-80*S//floor.lo)
    hits = HITS
    fail = sum(comb(hits,i)*9**(hits-i) for i in range(hits//2+1,hits+1))*ONE/10**hits
    short = (-(80-hits)**2*ONE/160).exp()
    union = 8*(short+fail)
    demand(union.hi<point(".00001").lo,"family error")
    return dict(shots_per_station=shots,hits=hits,group_mass=fmt(floor.lo),
                med_fail=fmt(fail.hi),short=fmt(short.hi),any_failure=fmt(union.hi))


def run(folder):
    path = folder/"series9.json"
    data = verified(path)
    demand(data["passed"] and data["order"]==9 and len(data["rows"])==2,"arc")
    cases = []
    minimum = ONE
    for row,z in zip(data["rows"],data["cases"],strict=True):
        chart = Long(row)
        demand(chart.label==z["delta"],"settings")
        settings = {}
        for tag in ("P","Q"):
            out = {}
            for name,detuned in (("exact",False),("drift",True)):
                u = setup(chart,z[tag],detuned)
                minimum = I(min(minimum.lo,u["probability"].lo))
                out[name] = dict(envelope=pair(u),targets={k:certify(u,point(k)) for k in TARGETS})
            settings[tag] = out
            print(z["delta"],tag,[out["drift"]["targets"][k]["N"] for k in TARGETS])
        demand((95*box(z["P"]["P"])-105*box(z["Q"]["P"])).lo>0,"separated at five percent")
        cases.append(dict(delta=z["delta"],stations=settings))
    return dict(**provenance(SOURCES,[path]),passed=True,cases=cases,split=fmt(CUT.lo),
                drift="around exact coexistence, temperature and coupling errors O(1/N)",
                calibration=fmt(GAIN.hi),grid=GRID,minimum_n=MIN_N,sampling=sampling(minimum))


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.input.resolve())
    print(result["sampling"])
    write(args.output,result)
