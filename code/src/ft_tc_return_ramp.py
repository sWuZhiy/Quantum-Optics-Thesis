"""How closely must a differential scan track the moving coexistence coupling?"""
from pathlib import Path
import argparse
import os
if __name__ == "__main__":
    for v in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[v] = "1"
import numpy as np
import scipy
from scipy.optimize import brentq
from ft_tc_return_mechanism_ring import Spectrum, MODULES, trace
from ft_tc_return_field import BASE, box, verified, demand, ONE, write, provenance

CODE = (*MODULES,"return_ramp","return_field","return_bounds","return_tables",
        "return_nodes","upper_join","enclosure","bridge_thermal","open_trace")


def rate(z):
    # fraction of g_c' which makes the ordered-side optical slope vanish
    a,b = box(z["along"]),box(z["fixed"])
    demand(a.hi<0<b.lo,"branch slopes")
    shortfall = 1/(1+b/(-a))
    rc = ONE-shortfall
    drift = -box(z["g"])*box(z["entropy"])/(2*box(z["P"]))
    demand(0<rc.lo and rc.hi<ONE.hi and drift.hi<0,"ramp domain")
    return dict(eta=rc.pair(),shortfall=shortfall.pair(),gc_prime=drift.pair())


def compare(s,d):
    t = brentq(lambda t:s.arc(t)["H"],.132,.142,xtol=1e-14)
    z = s.arc(t)
    slope = -z["g"]*z["ds"]/(2*z["P"])
    eta = 1/(1-z["Pt"]/z["Pt_fixed_g"])
    def ordered(y,ratio):
        p = 1/(16*(z["g"]+ratio*slope*y)**2)
        r = s.r0+s.poly(trace(s.table,t+y)[0])
        dr = r.deriv()
        x = brentq(lambda x:r(x)+x*dr(x)-p,z["x"]-.001,z["x"]+.001,xtol=1e-16)
        demand(2*dr(x)+x*r.deriv(2)(x)<0,"local stability")
        return p*x
    checks = []
    for h in (2e-7,1e-7):
        a,b = [(ordered(h,r)-ordered(-h,r))/(2*h) for r in (0.,1.)]
        # Both sides are evaluated along the local analytic continuation.
        checks.append(dict(step=h,fixed=a,along=b,eta=a/(a-b)))
    demand(s.check(t)<1e-11 and abs(checks[-1]["eta"]-eta)<5e-5,"finite difference")
    return dict(n=s.n,m=s.m,delta=d,T=t,P0=s.p0,eta=eta,Pt=z["Pt"],
                fixed=z["Pt_fixed_g"],direct=checks,trace_defect=s.check(t))


def run():
    path = BASE/"field/response.json"
    a = verified(path)
    info = provenance(CODE,[path])
    demand(a["passed"],"input")
    rows = [dict(delta=r["delta"],T=q["T"],**rate(q)) for r in a["rows"] for q in r["rows"]]
    marks = []
    for r in a["markers"]:
        d = float(r["delta"])
        z = r["crossing"]
        rates = rate(z)
        checks = [compare(Spectrum(n,d,.05,m),d) for n,m in ((8,16),(10,16),(12,16),(12,22))]
        tip = checks[-1]
        demand(abs(tip["T"]-checks[-2]["T"])<1e-7 and abs(tip["eta"]-checks[-2]["eta"])<1e-6,
               "order refinement")
        marks.append(dict(delta=r["delta"],T=z["T"],**rates,rings=checks))
        print(d,tip["T"],tip["eta"],flush=True)
    demand(info==provenance(CODE,[path]),"drift")
    return dict(**info,passed=True,numpy=np.__version__,scipy=scipy.__version__,rows=rows,
                markers=marks,scope="Local optical response only. Ring spectra are diagnostics.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    write(parser.parse_args().output,run())
