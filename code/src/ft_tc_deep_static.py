"""Fixed-coupling synthetic thermal scans in a local static zero-mode model."""
import argparse
from decimal import Decimal as D, localcontext
from functools import lru_cache
from math import ceil, factorial, sqrt
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import minimize_scalar
from scipy.special import roots_legendre

from ft_tc_deep_static_fit import fit_packet, recover
from ft_tc_global_report import ROOT, write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified

LOW = ROOT/"results"/"runs"/"2027-01-01-ft-tc-lower"
COUNTS = tuple(10**12*2**k for k in range(9))
DT = 40000
SPAN = 2600000
BLUR = 1.e-8
MODULES = ("deep_static","deep_static_fit","global_report","open_trace","scale_field","upper_join")


def midpoint(pair):
    a,b = map(D,pair)
    demand(a<=b,"inverted box")
    return (a+b)/2


def cheb(c,w):
    """Decimal Clenshaw value and derivative in the normalized beta coordinate."""
    a = b = u = v = D(0)
    for x in c[:0:-1]:
        u,v = 2*w*u-v+2*a,u
        a,b = 2*w*a-b+x,a
    return w*a-b+c[0],w*u-v+a


class Model:
    """Coexistence for the order-14 midpoint polynomial at one prescribed T."""
    def __init__(self,data,label,t0,cap):
        demand(data["order"]==7 and data["degree"]==300 and data["N"]==128,"moments")
        row, = [z for z in data["rows"] if z["delta"]==label]
        with localcontext() as ctx:
            ctx.prec = 52
            curves = [[midpoint(a) for a in line] for line in row["curves"]]
            demand(len(curves)==7 and all(len(line)==128 for line in curves),"curves")
            if label=="0.4001":
                c,h = D(60)/7,D(10)/7
            else:
                demand(label=="0.40005","field")
                c,h = midpoint(data["center"]),midpoint(data["half_width"])
            t = midpoint(t0)
            y = (1/t-c)/h
            a,b = zip(*(cheb(line,y) for line in curves))
            x = -a[1]/(2*a[2])
            # F=sum_i a_i x^i, D=x*(1/(16g^2)+F). Solve F_x=0.
            for _ in range(8):
                grad = sum(i*v*x**(i-1) for i,v in enumerate(a) if i>=1)
                curv = sum(i*(i-1)*v*x**(i-2) for i,v in enumerate(a) if i>=2)
                demand(curv>0 and x>0,"positive coexisting stationary point")
                x -= grad/curv
            demand(abs(grad)<D("1e-45"),"coexistence solve")
            m = -sum(v*x**i for i,v in enumerate(a))
            p = x*m
            q = x*sum(v*x**i for i,v in enumerate(b))/(h*t)
            g = 1/(4*m.sqrt())
            self.exact = dict(T=str(t),x=str(x),g=str(g),P=str(p),Q=str(q))
            self.t,self.x,self.g,self.p,self.q = map(float,(t,x,g,p,q))
            self.cap = float(cap)
            demand(0<self.x<.8*self.cap and self.q>0 and self.p>0,"reference")
            self.curves,self.center,self.hw = curves,c,h
            self.a = np.array(a,float)
            self.powers = self.x**np.arange(1,8)
            # x*(F(x)-F(xc)) has a double root at xc. Cancel it before
            # multiplying by N. Index i of a multiplies x^i in F.
            self.factor = np.array([sum((i-1-k)*self.a[i]*self.powers[i]
                                        for i in range(k+2,7)) for k in range(5)])
            self.sextic = self.a[2]*self.x**3
            self.height = -minimize_scalar(lambda u:-self.well(u),
                bounds=(0.,1.),method="bounded",options={"xatol":1e-13}).fun
            # Differences in coefficients are tiny. Expand in delta beta;
            # do not subtract two order-one float values of a2.
            poly = np.array(curves,float).T
            diffs = []
            for k in range(1,8):
                poly = np.polynomial.chebyshev.chebder(poly)
                diffs.append(np.polynomial.chebyshev.chebval(float(y),poly)
                             /factorial(k)/float(h)**k)
            self.diffs = np.array(diffs)

    def well(self,u):
        return u*(1-u)**2*np.polynomial.polynomial.polyval(u,self.factor)

    def changes(self,t):
        d = (self.t-t)/(t*self.t)
        return d[:,None]*np.polynomial.polynomial.polyval(d,self.diffs).T

    def check_change(self,t):
        with localcontext() as ctx:
            ctx.prec = 52
            delta = D.from_float(float(t))-D.from_float(self.t)
            t0 = D(self.exact["T"])
            def co(line,temp):
                return cheb(line,(1/temp-self.center)/self.hw)[0]
            exact = np.array([float(co(line,t0+delta)-co(line,t0))
                              for line in self.curves])
        error = np.abs(self.changes(np.array([t]))[0]-exact)
        return float(error@self.cap**np.arange(1,8))

    def observations(self,t,n,degree=64,cap_scale=1.,canonical=False):
        """On the reflected positive half-axis. Return means and sampling law."""
        demand(min(t)>.10 and max(t)<.14 and 0<cap_scale<=1.,"local scan")
        u,w = rule(sqrt(self.cap*cap_scale/self.x),degree)
        if canonical:
            logw = (n*self.q/self.t**2*(t-self.t)[:,None]*u
                  -n*self.sextic/self.t*u*(u-1)**2)
        else:
            inc = self.changes(t)*self.powers
            d = self.well(u)+u*np.polynomial.polynomial.polyval(u,inc.T)
            logw = -n*d/t[:,None]
        v = w*np.exp(logw-logw.max(axis=1,keepdims=True))
        v /= v.sum(axis=1,keepdims=True)
        return (v*u).sum(axis=1)*self.p,v,u*self.p


@lru_cache(maxsize=128)
def rule(radius,degree):
    demand(radius>1.15 and degree>=16,"quadrature interval")
    knots = (0.,.55,1.,1.15,radius)
    y,w = roots_legendre(degree)
    points,weights = [],[]
    for a,b in zip(knots,knots[1:]):
        points.append(.5*(a+b+(b-a)*y))
        weights.append(.5*(b-a)*w)
    return np.concatenate(points)**2,np.concatenate(weights)


def grid(t_ref,n):
    # Coarse prior only. No jump, latent heat, or barrier in the survey design.
    count = ceil((SPAN+5.e-9*n)/DT)
    return round(t_ref,8)+np.arange(-count,count+1)*(DT/n)


def load_models(folder):
    files,models,labels = [],{},{}
    for location,name,label in ((LOW,"refined.json","0.4001"),(folder,"peaks.json","0.40005")):
        files += [location/name,location/"moments.json"]
        doc,data = map(verified,files[-2:])
        case, = [row for row in doc["cases"] if row["delta"]==label]
        demand(doc["passed"],"unverified reference")
        for tag in ("P","Q"):
            station = case[tag]
            m = Model(data,label,station["T"],case["cut"])
            for k,v in dict(**m.exact,height=str(m.height)).items():
                lo,hi = map(D,station[k])
                demand(lo<=D(v)<=hi,"outside peak box "+k)
            key = f"s{len(models)+1}"
            models[key] = m
            labels[key] = dict(delta=label,station=tag,reference=m.exact,cap=m.cap,
                               height=m.height,sextic=m.sextic)
    return files,models,labels


def surveys(models):
    scans,audits = {},{}
    for key,m in models.items():
        scans[key],audits[key] = [],[]
        for n in COUNTS:
            t = grid(m.t,n)
            y = m.observations(t,n)[0]
            def check(**kw):
                return np.max(abs(y-m.observations(t,n,**kw)[0]))/m.p
            high = check(degree=96)
            cap = check(cap_scale=.9)
            sixth = check(canonical=True)
            phase = max(m.check_change(t[j]) for j in (0,-1))*n/min(t)
            demand(high<1.e-10 and phase<1.e-10 and sixth<.001 and
                   (n==10**12 or cap<1.e-7),"numerical cross-check")
            audits[key].append(dict(N=n,kappa=n*m.height/m.t,
                width=m.t*m.t/(n*m.q),grid_error=high,change_error=phase,
                cap_change=cap,sextic_change=sixth))
            scans[key].append(dict(N=n,T=t.tolist(),mean=y.tolist()))
    return scans,audits


def probe(t,y,n,m,blur=0.):
    try:
        f = recover(t,y,n,jitter=blur)
    except ValueError as err:
        return dict(rejected=str(err))
    return dict(P=f["P_corrected"]/m.p-1,Q=f["Q_corrected"]/m.q-1,
                shift=(f["center"]-m.t)*n*m.q/m.t**2)


def average(m,n,t,order):
    """Unresolved uniform temperature jitter averaged before the readout."""
    x,w = roots_legendre(order)
    return sum(.5*b*m.observations(t+BLUR*a,n)[0] for a,b in zip(x,w))


def stress(models):
    checks = {}
    for key,m in models.items():
        checks[key] = []
        for n in COUNTS[1:7]:
            t = grid(m.t,n)
            y,p,v = m.observations(t,n)
            reweighted = p*(1+5000*v)
            dy = t-round(m.t,8)
            row = dict(N=n,
                prefactor=probe(t,(reweighted*v).sum(axis=1)/reweighted.sum(axis=1),n,m),
                drift=probe(t,y+.001+2*dy+250000*dy**2,n,m),
                double_spacing=probe(t[::2],y[::2],n,m))
            if n>=4*10**12:
                mix = average(m,n,t,40)
                gap = max(abs(mix-average(m,n,t,28)))/m.p
                demand(gap<1.e-8,"jitter quadrature")
                row.update(blur_over_width=BLUR*n*m.q/m.t**2,blur_error=gap,
                    jitter=[probe(t,mix,n,m,blur=BLUR*scale) for scale in (0,.9,1.,1.1)])
            checks[key].append(row)
    return checks


def score(models,answers):
    """Worst absolute relative error over both set points for each field."""
    tables = []
    for keys in (("s1","s2"),("s3","s4")):
        rows = []
        for i,n in enumerate(COUNTS):
            errors = []
            for key in keys:
                m,z = models[key],answers[key][i]
                f = z["fit"]
                demand(z["N"]==n and z["quadrature_delta"]<1.e-6,"inverse fit")
                err = {k:abs(f[k]/m.p-1) for k in ("raw","wings","p","P_corrected")}
                err.update({k:abs(f[k]/m.q-1) for k in ("Q","Q_corrected")})
                for obs,truth in (("P",m.p),("Q",m.q)):
                    err[obs+"_windows"] = max([err[obs+"_corrected"]]+
                        [abs(alt[obs]/truth-1) for alt in z["alternative"]])
                    for test in ("sextic","extrapolated"):
                        if test in z:
                            err[obs+"_"+test] = abs(z[test][obs]/truth-1)
                errors.append(err)
            rows.append(dict(N=n,**{k:max(e[k] for e in errors) for k in errors[0]}))
        first = {}
        for obs in ("P","Q"):
            vals = [r[obs+"_windows"] for r in rows]
            first[obs] = next(n for j,n in enumerate(COUNTS) if max(vals[j:])<.02)
        tables.append(dict(ids=keys,first_retained_below_two_percent=first,rows=rows))
    return tables


def run(folder,output):
    src,models,labels = load_models(folder)
    meta = provenance(MODULES,src)
    scans,checks = surveys(models)
    blind = output/"static-survey.json"
    write(blind,dict(**meta,kind="Local static h^14. Fixed g, varying T. Synthetic means only.",
                     spacing_times_N=DT,survey_scale=SPAN,scans=scans))
    # Deserialize the measurement-only packet. Keep the fit independent of
    # curve coefficients, generating temperatures and the scored answers.
    answers = fit_packet(verified(blind)["scans"])
    errors = score(models,answers)
    controls = stress(models)
    final = provenance(MODULES,src+[blind])
    demand(all(final["hashes"][k]==v for k,v in meta["hashes"].items()),"source drift")
    return dict(**final,passed=True,scope="Static zero mode. Conditional local polynomial only.",
        numpy=np.__version__,scipy=scipy.__version__,sizes=COUNTS,labels=labels,
        half_windows=[8,10,12],jitter_half_width=BLUR,assumed_jitter_factors=[0,.9,1.,1.1],
        worst_relative_errors=errors,survey_checks=checks,fit_results=answers,
        stress_signed_relative_errors=controls)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",required=True,type=Path)
    cli.add_argument("--output",required=True,type=Path)
    opt = cli.parse_args()
    path = opt.output.resolve()
    if any((path/k).exists() for k in ("static.json","static-survey.json")):
        raise FileExistsError(path)
    doc = run(opt.input.resolve(),path)
    write(path/"static.json",doc)
    for z in doc["worst_relative_errors"]:
        print(z["ids"],z["first_retained_below_two_percent"])
