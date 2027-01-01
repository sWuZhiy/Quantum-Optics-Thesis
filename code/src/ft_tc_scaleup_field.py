"""Locate the largest spin free-energy gain on Chebyshev panels."""
import argparse
import json
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
from numpy.polynomial import chebyshev as cp
from scipy.fft import dct
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from ft_tc_scaleup_field_rings import demand, stem, FIELDS, temperatures, nodes, sha
from ft_tc_global_report import write
from ft_tc_scale_field import provenance


def load(root,label,n):
    files=list(root.glob("*/"+stem(n,label)+".npz"))
    demand(len(files)==1,"one table "+stem(n,label))
    with np.load(files[0],allow_pickle=False) as archive:
        return dict(archive)


def coefficients(values):
    out=dct(values,type=1,axis=0)/(values.shape[0]-1)
    out[1::2]*=-1
    out[[0,-1]]*=.5
    return out


def dropzero(coeff):
    # Divide by (1+y), discarding the residual value at y=-1.
    n=coeff.shape[0]-1
    out=np.zeros_like(coeff)
    for j in range(n,0,-1):
        q=coeff[j]-out[j]
        if j<n:
            q=q-out[j+1]/2
        out[j-1]=q*(1 if j==1 else 2)
    return out[:-1]


def panels(data,stride=1):
    deg=int(data["degree"])
    ends=data["panels"]
    for i,(a,b) in enumerate(zip(ends,ends[1:])):
        ids=slice(i*deg,(i+1)*deg+1,stride)
        center,scale=(a+b)/2,(b-a)/2
        press=data["pressure"][ids]-data["pressure"][0]
        heat=data["Ts"][ids]-data["Ts"][0]
        pf=coefficients(press)
        ph=coefficients(heat)
        if not i:
            pf=dropzero(pf)/scale
            ph=dropzero(ph)/scale
            stationary=cp.chebder(pf)
        else:
            deriv=cp.chebder(pf)
            stationary=np.pad(deriv,((0,1),(0,0)))*(center/scale)-pf
            stationary[1:]+=deriv/2
            stationary[:-2]+=deriv[1:]/2
            stationary[1]+=deriv[0]/2
        yield i,center,scale,pf,ph,stationary


def solve(data,stride=1):
    t=data["T"]
    best=np.zeros((len(t),5))
    for i,c,r,pf,ph,ss in panels(data,stride):
        for j,poly in enumerate(ss.T):
            if poly[0]+sum(abs(poly[1:]))<0:
                if not i:
                    best[j,0]=best[j,4]=cp.chebval(-1,pf[:,j])
                continue
            roots=cp.chebroots(poly)
            roots=[v.real for v in roots if abs(v.imag)<1e-9 and -1<v.real<1]
            for y in [-1,1,*roots]:
                x=c+r*y
                m=cp.chebval(y,pf[:,j])/(x if i else 1)
                if i==0 and y==-1:
                    best[j,4]=m
                if m>best[j,0]:
                    q=cp.chebval(y,ph[:,j])*(1 if i else x)
                    best[j,:4]=m,x,x*m,q
    demand(np.all(best[:,0]>0) and np.all(best[:,1]<data['panels'][-1]),'field coverage')
    return best

def accelerated(a,b):
    n=float(b["n"])
    demand(a["n"]+1==n and np.array_equal(a["x"],b["x"]) and
           np.array_equal(a["T"],b["T"]) and a["delta"]==b["delta"],"adjacent")
    t=b["T"][None,1:]
    u=(a["pressure"][:,1:]-b["pressure"][:,1:])
    v=(a["Ts"][:,1:]-b["Ts"][:,1:])
    z=u/t
    good=(u>1e-14)&(z<np.log(2)/(n*(n-1)))
    lo,hi=np.zeros_like(z),np.ones_like(z)
    for _ in range(46):
        r=(lo+hi)/2
        diff=np.log1p(r**(n-1))/(n-1)-np.log1p(r**n)/n
        lo=np.where(diff<=z,r,lo)
        hi=np.where(diff>z,r,hi)
    r=np.where(good,(lo+hi)/2,0.)
    bias=t*np.log1p(r**n)/n
    ratio=r*(1+r**(n-1))/(1-r)
    p=b["pressure"].copy()
    q=b["Ts"].copy()
    p[:,1:]-=bias
    q[:,1:]-=bias+ratio*(v-u)
    return dict(b,pressure=p,Ts=q,bad=np.sum(z>=np.log(2)/(n*(n-1))))

def jwdata(x,t,nk=1024):
 h=np.sqrt(x)
 k=(np.arange(nk)+.5)*np.pi/nk
 e=np.sqrt(.16+x-.8*h*np.cos(k))
 a=e[None,:]/t[1:,None]
 p=np.exp(-a)
 y=t[1:,None]*np.log1p(p)
 return np.r_[e.mean()/2,e.mean()/2+y.mean(axis=1)],np.r_[0,(y+e*p/(1+p)).mean(axis=1)]
def jwtable(nk=1024):
 t=temperatures()
 ends=[0,.05,.1,.14,.15,.16,.17,.2,.3,.45,.85,1.45,2.75,8]
 x=nodes(ends,16)
 press,heat=(np.asarray(z) for z in zip(*[jwdata(v,t,nk) for v in x]))
 return dict(x=x,T=t,degree=16,panels=ends,pressure=press,Ts=heat)

def summarize(t,rows):
    """Three-point stationary interpolations on the ordered branch only."""
    m,x,p,q,a=rows.T
    active=x>1e-7
    def at(z,r):
        return dict(T=float(z),g=float(.25/np.sqrt(r[0])),x=float(r[1]),P=float(r[2]),
                    Q=float(r[3]),alpha=float(r[4]))
    def peak(y):
        j=int(np.argmax(y))
        result=at(t[j],rows[j])
        if j==0 or j==len(t)-1 or not np.all(active[j-1:j+2]):
            return dict(result,interior=False,bracket=[float(t[j])]*2)
        l,r=t[j]-t[j-1],t[j+1]-t[j]
        # 3-point quadratic through nonuniform data.
        d1,d2=(y[j]-y[j-1])/l,(y[j+1]-y[j])/r
        if d1<=d2:
            return dict(result,interior=False,bracket=[float(t[j])]*2)
        u=(r*d1+l*d2)/(2*(d1-d2))
        demand(-l<=u<=r,"peak outside neighbors")
        weights=np.array([u*(u-r)/(l*(l+r)),(u+l)*(r-u)/(l*r),u*(u+l)/(r*(l+r))])
        return dict(at(t[j]+u,weights@rows[j-1:j+2]),interior=True,
                    bracket=[float(t[j-1]),float(t[j+1])])
    if not active.any():
        return dict(active=0)
    top,heat=peak(p),peak(q)
    first=float(t[active][0])
    end=float(t[active][-1])
    gain=top["P"]-p[0]
    report=dict(active=int(active.sum()),first=first,last=end,P0=float(p[0]),
                P_peak=top,Q_peak=heat,Q_min=peak(-q),increase=float(gain),
                dT=heat["T"]-top["T"],dg=top["g"]-heat["g"])
    if heat["Q"]>0 and heat["T"]>top["T"]:
        spline=CubicSpline(t,rows)
        def balance(z):
            v=spline(z)
            return v[2]/top["P"]-v[3]/heat["Q"]
        if balance(top["T"])>0 and balance(heat["T"])<0:
            z=brentq(balance,top["T"],heat["T"])
            point=at(z,spline(z))
            report.update(joint=point,fraction=point["P"]/top["P"])
    return report


def worker_files(folder):
    files=[]
    for f in sorted(folder.glob("*/status.json")):
        record=json.loads(f.read_bytes())
        demand(record["phase"]=="complete","unfinished job")
        demand(record["hashes"]["code/src/ft_tc_scaleup_field_rings.py"]==
               sha(Path(__file__).with_name("ft_tc_scaleup_field_rings.py")),"source drift")
        demand({stem(record["n"],d)+".npz" for d in record["labels"]}==
               set(record["samples"]),"missing sample")
        files.append(f)
        for name,z in record["samples"].items():
            p=f.parent/name
            demand(z["sha256"]==sha(p),"worker hash")
            files.append(p)
    return files


def scan(folder,label):
    tables=[]
    for n in range(9,15):
        if n==14 and not list(folder.glob("*/"+stem(n,label)+".npz")):
            continue
        data=load(folder,label,n)
        demand(data["n"]==n and str(data["delta"])==label and
               np.allclose(data["x"],nodes(),atol=2e-15,rtol=0)
               and np.allclose(data["T"],temperatures(),atol=2e-15,rtol=0),"table axes")
        tables.append(data)
    raw=[]
    t=temperatures()
    for data in tables:
        raw.append(dict(n=int(data["n"]),**summarize(t,solve(data))))
    results=[]
    for n in range(len(tables)-2,len(tables)):
        cur=accelerated(tables[n-1],tables[n])
        y=solve(cur)
        results.append(dict(n=int(cur["n"]),bad=int(cur["bad"]),**summarize(t,y)))
    coarse=solve(cur,2)
    delta=dict(label=label,raw=raw,accelerated=results,half_x=summarize(t,coarse),
               half_T=summarize(t[::2],y[::2]),curve=y.tolist())
    return delta


def run(folder):
    worker=folder/"worker"
    src=worker_files(worker)
    demand(len(src)==167,"9 worker manifests and 158 arrays")
    out=[]
    for d in FIELDS:
        row=scan(worker,d)
        out.append(row)
        print(d,row["accelerated"][-1].get("dT"),flush=True)
    jw=[]
    for n in (256,512):
        v=jwtable(n)
        y=solve(v)
        jw.append(dict(nk=n,**summarize(v["T"],y),curve=y.tolist()))
    return dict(**provenance(("scaleup_field","scaleup_field_rings","scale_field","global_report"),
                             sorted(src)),passed=True,cases=out,JW=jw,T=temperatures().tolist(),
                columns=["M","x","P","Q","alpha"],
                scope="Finite spin-ring ED and a two-eigenvalue estimate, no rigorous "
                      "thermodynamic convergence. JW is a separate quadrature at Delta=0.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.output.parent.resolve()))
