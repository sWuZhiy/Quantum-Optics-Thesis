"""Check the sign of the activation coefficient along the retuned zero-temperature solution."""
import argparse
from pathlib import Path
import numpy as np
from numpy.polynomial import Chebyshev as Cheb
from scipy.fft import dct
from ft_tc_descent_tangent import MODULES, data_source, probe, check, write
from ft_tc_threshold_moments import CODE as MC, OUT, nodes
from ft_tc_global_report import sha

CODE=tuple(dict.fromkeys((*MODULES,*MC,"threshold_band")))
BANDS=((.14,.19),(.19,.30),(.30,.35),(.35,.38))
FIELDS=("x","h","P","B","L","kappa","a","gap","g")
STEPS=((12,6,.0003,.016),(16,9,.0002,.01),(20,12,.00015,.008))


def model(d,D,dx,dk):
    h=np.interp(d,[.14,.15,.175,.2,.225,.25,.275,.3,.325,.35,.365,.375,.38],
                [.658,.653,.637,.617,.591,.559,.521,.475,.418,.348,.294,.25,.224])
    v=probe(d,D,h,dx,dk)
    return {k:v[k] for k in ("delta",*FIELDS)} | dict(
        stationarity=v["rows"][0]["f"],residual=max(s["exc_res"] for s in v["rows"]))


def fit(rows,key,band):
    p=dct([a[key] for a in rows],type=1)/(len(rows)-1)
    p[[0,-1]]*=.5
    return Cheb(p,domain=band)


def roots(p):
    r=p.roots()
    l,h=p.domain
    return np.sort(r.real[(np.abs(r.imag)<1.e-8)&(r.real>l)&(r.real<h)])


def span(p):
    a=p(np.r_[p.domain,roots(p.deriv())])
    return [a.min(),a.max()]


def data(band):
    steps=[]
    prev=None
    for m,D,dx,dk in STEPS:
        pts=[model(d,D,dx,dk) for d in nodes(m,*band)]
        polys={k:fit(pts,k,band) for k in FIELDS}
        changes={k:max(map(abs,span(polys[k]-prev[k]))) for k in polys} if prev else {}
        ranges={k:span(p) for k,p in polys.items()}
        p=polys["B"]
        r=roots(p)
        extrema=roots(p.deriv())
        check(len(r)==int(band==BANDS[0]) and min(ranges[k][0] for k in FIELDS if k!="B")>0,
              "activation conditions")
        check(max(abs(w["stationarity"]) for w in pts)<2.e-12,"stationary residual")
        check(max(abs(w["residual"]) for w in pts)<1.e-10,"tangent residual")
        check(max(v["gap"]-.8-v["delta"] for v in pts)<0,"normal branch gap")
        print(band,m,D,r,extrema,changes,flush=True)
        steps.append(dict(m=m,D=D,dx=dx,dk=dk,raw=pts,ranges=ranges,drift=changes,
                          roots=list(map(float,r)),extrema=list(map(float,extrema))))
        prev=polys
    return dict(bounds=band,steps=steps)


def run():
    info=data_source(CODE)
    rec=[data(b) for b in BANDS]
    check(info==data_source(CODE),"input drift")
    return dict(**info,passed=True,sections=rec,
                scope="Continuous polynomial interpolation of a stationary variational branch. "
                "No bound on exact gap or interpolation remainder.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
