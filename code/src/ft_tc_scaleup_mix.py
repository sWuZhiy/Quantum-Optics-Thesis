"""Static centroid crossover with optional Gaussian imaginary-time correction.

Numerical estimates for specified estimators. This is NOT a finite-quantum
certificate. The spin pressure is taken from finite-field input spectra,
not from the thermodynamic Landau chart.
"""
import argparse
from functools import lru_cache
import math
from pathlib import Path
import numpy as np
from numpy.polynomial import Chebyshev
from numpy.polynomial.polynomial import polyval
from scipy.optimize import brentq, minimize_scalar
from scipy.special import roots_legendre
from ft_tc_global_report import write
from ft_tc_upper_join import verified
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance

CODE=("scaleup_mix","scaleup_rings","global_report","upper_join","open_trace","scale_field")


@lru_cache(None)
def grid(vmax,k):
    z,w=roots_legendre(k)
    knots=[0,.015,.055,.17,.40,.6,.8,.94,.985,1,1.015,1.06,1.16,1.30]
    demand(vmax>1.30 and k>=8,"quadrature domain")
    knots.append(vmax)
    a,b=np.array(knots[:-1])[:,None],np.array(knots[1:])[:,None]
    return ((a+b+(b-a)*z)/2).ravel(),(w*(b-a)/2).ravel()


def curve(row,tag,degree=10,step=1):
    """Smoothed least squares at Lobatto nodes, with zero enforced exactly."""
    x=np.array(row["x"])[::step]
    y=np.array(row["samples"][tag]["thermal"])[::step]
    demand(5<=degree<len(x) and row["x"][-1]==x[-1],"fit")
    f=[]
    for v in y.T:
        p=Chebyshev.fit(x,v,degree)
        f.append(p-p(0.))
    error=np.max(np.abs(y-np.array([a(x) for a in f]).T),axis=0)
    return f,error.tolist()


class Mixture:
    """All variables are intensive except N and the dynamic correction."""
    def __init__(self,s,f,dyn=None,k=28,vmax=1.54):
        self.s=s
        self.t=s["T"]
        self.m=1/(16*s["g"]**2)
        self.f=f
        self.k=k
        self.vmax=vmax
        self.dyn=dyn
        self.v,self.w=grid(vmax,k)
        self.x=s["x"]*self.v**2
        self.y=[a(self.x) for a in f]
        self.p=self.m*self.x
        self.modes=[0.,0.,0.]
        self.dbeta=self.dg=[0.,0.,0.]
        if dyn is not None:
            u=self.x/float(dyn["x_ref"])
            def modes(key):
                return [polyval(u,[float(a) for a in dyn[key][m]]) for m in ("logZ","E","n")]
            self.modes=modes("fit")
            self.dbeta=modes("fit_beta")
            self.dg=modes("fit_g")
            demand(abs(dyn["T"]-self.t)<1e-9 and abs(dyn["g"]-s["g"])<1e-4,"mode station")
            self.mode_g=dyn["g"]
            demand(max(u)<=3.001,"dynamic interpolation domain")
        barrier=f[0](s["x"]/3)
        self.a=barrier*27/(4*self.t)
        demand(self.a>0,"positive barrier")

    def fields(self,y,dt):
        # D'=(D-U)/T and D''=-Cv/T. All spin backgrounds already removed.
        d,e,c,cp=y
        t=self.t
        return (d+(d-e)*(dt/t)-c*dt**2/(2*t)+(c/t-cp)*dt**3/(6*t),
                e+c*dt+.5*cp*dt**2)

    def at_grid(self,dt):
        return self.fields(self.y,dt)

    def prepare(self,dt,dg=0.):
        t=self.t+dt
        dm=-self.m*dg*(2*self.s["g"]+dg)/(self.s["g"]+dg)**2
        d,e=self.at_grid(dt)
        db=-dt/(t*self.t)
        h=dg+self.s["g"]-getattr(self,"mode_g",self.s["g"])
        l,b,n=(val+db*dbeta+h*dgain for val,dbeta,dgain in
               zip(self.modes,self.dbeta,self.dg,strict=True))
        logw=np.log(self.w)+l
        cost=(d+dm*self.x)/t
        return cost,logw,self.p+dm*self.x,e+dm*self.x,n-t/2,b-t/2+1/math.expm1(1/t)

    def arguments(self,dt):
        return self.f

    def thermodynamic(self,dt):
        def vals(u):
            return self.fields([f(u*self.s["x"]) for f in self.arguments(dt)],dt)
        result=minimize_scalar(lambda u:vals(u)[0],bounds=(.54,1.45),
                               method="bounded",options={"xatol":1e-13})
        demand(result.success and .55<result.x<1.44,"departed well")
        return (self.s["x"]*self.m*result.x,vals(result.x)[1]) if result.fun<0 else (0.,0.)

    def infinite(self,tau):
        return self.ratios(np.subtract(self.thermodynamic(tau),self.thermodynamic(-tau)))

    def ratios(self,diff):
        return np.array([diff[0]/self.s["P"],diff[1]/self.s["Q"]])

    def summary(self):
        s=self.s
        F=self.f[0]
        x0=s["x"]
        z=brentq(lambda x:F.deriv()(x)*x-F(x),.7*x0,1.25*x0,xtol=1e-16)
        m=self.m-F(z)/z
        g=.25/math.sqrt(m)
        return dict(dg=g-s["g"],dP=z*m/s["P"]-1,dQ=(self.f[1](z)+(m-self.m)*z)/s["Q"]-1,
                    pressure=F(z),a=self.a,
                    ratio_prefactor=math.sqrt(2*F.deriv()(0)/(z*F.deriv(2)(z))))

    def average(self,prepared,N):
        c,l,p,e,n,b=prepared
        y=l-N*c
        w=np.exp(y-np.max(y)); w/=w.sum()
        return np.array([w@(p+n/N),w@(e+b/N),w@(self.v**2>1/3)])

    def estimator(self,tau,dg=0.):
        low=self.prepare(-tau,dg)
        high=self.prepare(tau,dg)
        def calc(N):
            z,w=self.average(low,N),self.average(high,N)
            return self.ratios(w-z),np.array([z[2],w[2]])
        return calc

    def threshold(self,tau,dg=0.,eps=.05,samples=32):
        # First crossing in the search range. Guarded by a larger-N scan.
        calc=self.estimator(tau,dg)
        scale=math.log((2-eps)/eps)*self.t**2/(tau*self.s["Q"])
        def error(r):
            return float(max(abs(calc(scale*r)[0]-1)))-eps
        r=np.geomspace(.15,5.,samples)
        z=np.array([error(u) for u in r])
        hits=np.flatnonzero(z<=0.)
        if not len(hits):return None
        i=hits[0]
        demand(i>0,"extend size scan to the left")
        root=brentq(error,r[i-1],r[i],xtol=1e-11)
        N=scale*root
        ratios,weights=calc(N)
        return dict(N=N,two_state=scale,ratio=ratios.tolist(),ordered=weights.tolist(),
                    aN=self.a*N,first_r=float(r[i-1]),stable_scan=bool(max(z[i:])<=0),
                    scan_limit=scale*5,neighbors=[calc(N*v)[0].tolist() for v in (.95,1.05,2.,4.)])


class Table:
    """Chebyshev surface of free and internal energy sampled at finite h and T."""
    def __init__(self,row,tag,degree=18,tdegree=8,xstep=1):
        data=row["samples"][tag]
        t,h,g=(data[m] for m in ("T","h","g"))
        self.pilot=(t,h,g)
        x=np.array(row["x"])[::xstep]
        v=np.array(row["relative_dt"])
        vals=np.array(data["thermal"])[::xstep]
        demand(degree<len(x) and tdegree<len(v),"table orders")
        self.extent=x[-1]
        self.r=v[-1]
        cx=np.polynomial.chebyshev.chebvander(2*x/self.extent-1,degree)
        ct=np.polynomial.chebyshev.chebvander(v/self.r,tdegree)
        self.mat=[]
        self.errors=[]
        for i in range(2):
            mat=np.linalg.pinv(cx)@vals[:,:,i]@np.linalg.pinv(ct).T
            mat[0,:]-=np.polynomial.chebyshev.chebval(-1,mat)
            self.mat.append(mat)
            self.errors.append(abs(cx@mat@ct.T-vals[:,:,i]).max())
        D,U=self.slice(0.,0.)
        z=brentq(lambda x:D.deriv()(x)*x-D(x),.77*h*h,1.21*h*h,xtol=1e-16)
        self.dm=-D(z)/z
        M=1/(16*g*g)+self.dm
        self.s=dict(T=t,g=.25/math.sqrt(M),x=z,P=M*z,Q=U(z)+self.dm*z)
        F=self.slice(0.,self.dm)[0]
        demand(F.deriv(2)(z)>0 and F.deriv()(0)>0 and self.s["Q"]>0,"thermal well")
        test=np.linspace(0,self.extent,257)
        demand(min(F(test))>=-1.e-13,"lower sampled solution")

    def slice(self,dt,dm):
        v=dt/(self.r*self.pilot[0])
        demand(abs(v)<=1.00001,"temperature interpolation")
        co=[]
        for mat in self.mat:
            a=np.polynomial.chebyshev.chebval(v,mat.T)
            a[:2]+=self.extent*dm/2
            co.append(Chebyshev(a,domain=[0,self.extent]))
        return co


class Wider(Mixture):
    def __init__(self,table,dyn=None,k=28,vmax=1.54):
        self.table=table
        super().__init__(table.s,table.slice(0.,table.dm),dyn,k,vmax)
        demand(self.x.max()<table.extent,"outside pressure samples")

    def arguments(self,dt):
        return self.table.slice(dt,self.table.dm)

    def fields(self,y,dt):
        return y

    def at_grid(self,dt):
        return [f(self.x) for f in self.arguments(dt)]


def windows(m):
    """Compare at matched infinite-size bias caps (design, not a bound)."""
    goal={}
    high=m.s.get("tau",m.t*.0002)
    for name,target in (("one",.01),("four",.04)):
        def cost(tau):
            return max(abs(m.infinite(tau)-1))-target
        while cost(high)<0:
            high*=1.33
        goal[name]=brentq(cost,high*1.e-3,high,xtol=1e-15)
    if "tau" in m.s:
        goal["original"]=m.s["tau"]
    elif m.s["P"]>.04 and m.s["T"]>.17:
        goal.update(example=.01*m.t,strict=.0007)
    elif .020<m.s["P"]<.025:
        goal["example"]=.004*m.t
    return goal


def fixed(m,tau,details=False):
    central=m.threshold(tau)
    demand(central and central["stable_scan"],"no stable threshold")
    c=central["N"]
    calc=m.estimator(tau)
    scan=np.geomspace(1.001,10.,24)
    checks=np.array([calc(c*u)[0] for u in scan])
    demand(max(abs(checks-1).flat)<.05 and max(abs(m.infinite(tau)-1))<.05,"window invalid")
    dg=tau*m.s["Q"]*m.s["g"]/(2*m.t*m.s["P"])
    result=dict(tau=tau,inf=m.infinite(tau).tolist(),threshold=central,
                g_scale=dg,min_scan=checks.min(axis=0).tolist(),max_scan=checks.max(axis=0).tolist())
    if details:
        result["offsets"]=[dict(fraction=v,N=m.threshold(tau,v*dg)["N"]) for v in (-.5,-.2,.2,.5)]
        result["scan"]=[dict(N=u*c,ratio=calc(u*c)[0].tolist()) for u in np.geomspace(.35,10,61)]
    return result


def station(rows,tag,dyn,s=None):
    def make(i=-1,mode=dyn,how="ref",**opts):
        row=rows[i]
        if s is None:
            k,kt,step={"ref":(18,8,1),"low":(15,6,1),"high":(21,10,1),"sparse":(12,8,2)}[how]
            table=Table(row,tag,k,kt,step)
            return Wider(table,mode,**opts)
        degree,step={"ref":(10,1),"low":(8,1),"high":(13,1),"sparse":(8,2)}[how]
        return Mixture(s,curve(row,tag,degree,step)[0],mode,**opts)

    m=make()
    settings=windows(m)
    results={name:fixed(m,tau,True) for name,tau in settings.items()}
    def cost(z):
        return {name:z.threshold(tau)["N"] for name,tau in settings.items()}

    history=[]
    for i,r in enumerate(rows):
        z=make(i)
        hist=dict(L=r["L"],g=z.s["g"],P=z.s["P"],Q=z.s["Q"],summary=z.summary())
        # Short rings may shift g past the actual window. Do not recenter
        # the weak-jump protocol to hide this effect.
        if s is None or r["L"]>=10:
            hist["N"]=cost(z)
        history.append(hist)
    diagnostics=dict(static=cost(make(mode=None)),low=cost(make(how="low")),
                     high=cost(make(how="high")),sparse=cost(make(how="sparse")),
                     fine=cost(make(k=52)),short=cost(make(vmax=1.40)),
                     long=cost(make(vmax=1.67)),L12=history[-2]["N"])
    changes={method:max(abs(z[key]/results[key]["threshold"]["N"]-1) for key in z)
             for method,z in diagnostics.items()}
    return dict(s=m.s,windows=results,history=history,diagnostics=diagnostics,max_shift=changes)


def run(root):
    paths=[root/p for p in ("thermal/rings.json","thermal/wide.json","dyn/dynamic.json",
                            "dyn/extension.json")]
    r,w,d,e=map(verified,paths)
    cases={}
    for data,dyn in ((r,d),(w,e)):
        for label,rows in data["cases"].items():
            cases[label]={}
            for tag in ("P","joint","Q"):
                anchor=data.get("settings",{}).get(label,{}).get(tag)
                out=station(rows,tag,dyn["cases"][label][tag],anchor)
                cases[label][tag]=out
                print(label,tag,{k:round(z["threshold"]["N"]) for k,z in out["windows"].items()},
                      {k:round(v,7) for k,v in out["max_shift"].items()},flush=True)
    return dict(**provenance(CODE,paths),passed=True,cases=cases,
                scope="SPA plus Gaussian nonzero modes. Finite-window mean estimates, not guarantees.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
