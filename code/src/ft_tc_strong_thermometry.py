"""Two separate thermometry questions at the same coexistence settings.

Necessary resources if the corrected mean heat is within 5 percent and
one can tell the two Gibbs preparations apart. A sufficient one-shot
energy test needs neither a Fock cutoff nor a phase-mixture ansatz.
"""
import argparse
from pathlib import Path

from ft_tc_deep_bound import spin_zero, upper_log
from ft_tc_enclosure import I, ONE, S, fmt
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, power, provenance
from ft_tc_strong_chart import Strong
from ft_tc_strong_size_kernel import lo, hi, PI_ROOT, quantum, decay
from ft_tc_strong_size_mean import bounds, SOURCES
from ft_tc_upper_join import verified

TOL = point(".05")


def necessary(t,q,heat,tau):
    # Jeffreys divergence, in the convention D(p||r)+D(r||p).
    db = 2*tau/(t*t-tau*tau)
    alpha = point("2.94443897")
    demand(0<tau.lo<=tau.hi<t.lo and (alpha.exp()).hi<19*S and
           min(heat.lo,q.lo)>0,"energy or log")
    cap = db*((1+TOL)*q+2*tau*hi(heat))
    n = (2*(1-2*TOL)*alpha/cap).lo
    return dict(min_N_times_m=-(-n//S),J_per_site_max=fmt(cap.hi))


def certify(c,z,setting):
    v = bounds(c,z)
    t,x,q = v["t"],v["x"],v["q"]
    b,B = lo(v["c"]),hi(v["c"])
    tau = point(setting["tau"])
    res = necessary(t,q,v["heat"],tau)
    # Bounds relative to the unmodified zero-field spin partition function.
    cool,warm = t-tau,t+tau
    tm = t-tau*tau/t
    db = tau/(warm*cool)
    far = v["gap"]-v["tail"]*tau*tau/t
    gamma = 2*far/(b*x*x)
    A = b*power(x,3)/(2*warm)
    kappa = B/b
    k0 = kappa+2*tau*v["L"]/(b*x*x)
    k1 = kappa*point("5.3361")
    demand(tau.hi<v["cap"].lo and far.lo>0 and kappa.lo>=S
           and v["U"].lo>point("1.21").hi,"thermometry domain")
    # v=h/sqrt(x). At A*N>=100 the two lower windows have radii <=.1.
    floor = max(10**6,-(-100*S//A.lo))
    factor = 2*decay(A*floor*gamma*v["U"]/2).hi
    upper = PI_ROOT*(4+I(factor)/gamma.sqrt())
    central = 4*ONE/(3*k0.sqrt())
    ordered = 4*ONE/(3*k1.sqrt())
    # exp(beta_mid/2)/centroid(beta_endpoint) <= exp(db)*quantum(warm)/RING.
    amp = quantum(warm)*db.exp()*tm/cool
    pref_c,pref_h = amp*upper/central,amp*upper/ordered
    diff = x*lo(v["s"].val(x,0,1))*tau/warm
    # Test chosen using the infinite-chain jump, not an estimator of it.
    rc = db*q/2
    rh = diff-rc
    demand(0<rc.lo and 0<rh.lo and lo(k0).lo>=S and lo(k1).lo>=S,"test gap")
    threshold = spin_zero(tm,c.d)[0]+q/2
    def requirement(pref,r):
        return -(-(upper_log(pref/TOL)/r).hi//S)
    n = max(floor,requirement(pref_c,rc),requirement(pref_h,rh))
    errs = (hi(pref_c)*decay(rc*n),hi(pref_h)*decay(rh*n))
    demand(max(e.hi for e in errs)<TOL.lo and res["min_N_times_m"]<=max(n,setting["N"]),
           "one-shot test")
    return dict(**res,tau=setting["tau"],threshold=threshold.pair(),
                sufficient_N=n,floor=floor,mean_N=setting["N"],
                cold_error=fmt(errs[0].hi),hot_error=fmt(errs[1].hi),
                rate_c=fmt(rc.lo),rate_h=fmt(rh.lo),pref_c=fmt(pref_c.hi),pref_h=fmt(pref_h.hi),
                ratio_to_floor=(n*ONE/res["min_N_times_m"]).pair())


def run(folder):
    paths = [folder/(s+".json") for s in ("join9","moments9","peaks9","size_mean")]
    valid,moments,peaks,means = rows = list(map(verified,paths))
    demand(all(x["passed"] for x in rows) and means["target"]=="0.05","inputs")
    data = []
    for r,u in zip(peaks["cases"],means["cases"],strict=True):
        c=Strong(moments,r["delta"])
        demand(c.label==u["delta"],"section")
        stations = {k:certify(c,z,u["stations"][k]["exact"]["best"])
                    for k,z in r["stations"].items()}
        data.append(dict(delta=c.label,stations=stations))
    return dict(**provenance((*SOURCES,"strong_thermometry"),paths),
                passed=True,cases=data,error=fmt(TOL.lo),
                scope="Two equal-prior temperatures. Fixed Hamiltonian, calibrated total energy.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    record=run(args.input.resolve())
    for row in record["cases"]:
        print(row["delta"],[(k,v["min_N_times_m"],v["sufficient_N"],v["mean_N"])
              for k,v in row["stations"].items()])
    write(args.output,record)
