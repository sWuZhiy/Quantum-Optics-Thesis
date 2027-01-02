"""Low-T crossover with an independent normalization of the peak exponent and prefactor."""
import argparse
from pathlib import Path
import numpy as np
from numpy.polynomial import Chebyshev
from ft_tc_descent_dispersion import (CODE as PREV, measure, predict, ground, tangent, gap,
                                      data_source, check, write, probe)
from ft_tc_threshold_band import nodes,fit,roots,CODE as BC
from ft_tc_threshold_corridor import read_band, BPATH, CODE as CC
from ft_tc_threshold_ritz import coeff, line
from ft_tc_threshold_boxes import prove, Box, S


CODE=tuple(dict.fromkeys((*BC,*PREV,*CC,"threshold_laplace")))
DOMAIN=(.14,.151)
SETTINGS=((6,.00045,.34,7,.0006),(9,.0004,.30,8,.0004),(12,.00035,.28,8,.0003))
SAMPLES=(.14770,.14771,.147725,.14775,.1478,.1479,.148,.14825,.1485,.149,.15,.151,.155,.16,.17)


def band(d,D,dx,k):
    a=probe(d,D,.654-.6*(d-.1477),dx,.02)
    x=a['x']
    values=[]
    for j in (0,1,-1,2,-2):
        h=np.sqrt(x+j*dx)
        _,s,m=ground(d,h,D)
        g=tangent(s,m,d,h)
        v=[gap(g,y) for y in k]
        check(max(w[1] for w in v)<1.e-10,"excitation residual")
        values.append([w[0] for w in v])
    e,f,g,u,v=np.array(values)
    b=-x*(8*(f-g)-u+v)/(12*dx)
    return a,e,b


def expansion(d,D,dx,kmax,n):
    # Fit the dispersion in k^2 near the minimum. b(k) is -x times the partial derivative.
    w=nodes(n,0.,kmax**2)
    v,e,b=band(d,D,dx,np.sqrt(w))
    a,c=[Chebyshev.fit(w,z,n,domain=(0,kmax**2)).convert(kind=np.polynomial.Polynomial).coef for z in (e,b)]
    x,a2,a4=v['x'],a[1],a[2]
    L=1-v['kappa']-.5*c[1]/a2
    U=.75*(c[2]/a2**2-2*a4*c[1]/a2**3)
    check(a2>0 and L>0 and abs(c[0]-v['B'])<1e-9,"momentum expansion")
    return dict(d=d,x=x,B=v['B'],kappa=v['kappa'],L=L,U=U,gap=v['gap'],a=a2,c4=a4,
                energies=e.tolist(),responses=b.tolist())


def limits(center,D,dx,kmax,n,dd):
    v=[expansion(center+i*dd,D,dx,kmax,n) for i in (0,1,-1,2,-2)]
    def slope(key):
        a,b,c,d,e=[q[key] for q in v]
        return (8*(b-c)-d+e)/(12*dd)
    q=v[0]
    g,L,U,k,a=[q[k] for k in ('gap','L','U','kappa','a')]
    b1,G1,L1=map(slope,('B','gap','L'))
    b,p,m,w,y=[u['B'] for u in v]
    b2=(-30*b+16*(p+m)-w-y)/(24*dd**2)
    r=b1/L
    s=(b2-L1*r+U*r*r)/L
    A=g/r
    norm=k*g*np.sqrt(4*np.pi*a)
    C=L*r**2.5/norm*np.exp(-1-G1/r+g*s/r**2)
    CB=np.exp(-1+g*U/L)/(norm*L**1.5)
    check(min(A,C,r)>0,"singular constants")
    return dict(D=D,dx=dx,kmax=kmax,n=n,dd=dd,b1=b1,b2=b2,G1=G1,L1=L1,samples=v,
                r1=r,r2=s,p2=s-r*r/g,A=A,C=C,local_C=CB)


def compare(center,lim,d,D,N,dx):
    # Independently integrate the full band, with no fit to peak locations/heights.
    v=measure(d,D,N,dx,.02)
    p=predict(v)
    a=expansion(d,D,dx,.28,8)
    z=d-center
    B,L,g,k,aa,U=[a[j] for j in ('B','L','gap','kappa','a','U')]
    check(B>0,"positive side")
    A,C=lim["A"],lim["C"]
    logk=np.log(10.)*p['log10_K']
    est=np.log(C)+2.5*np.log(z)-A/z
    normalized=logk+g*L/B-2.5*np.log(B)
    pref=-1+g*U/L-np.log(k*g*np.sqrt(4*np.pi*aa)*L**1.5)
    rt=lim["r1"]*z
    return dict(prediction=p,fit=a,z=z,log10_est=est/np.log(10.),
                exponent=-logk*z,corrected=z*(np.log(C)+2.5*np.log(z)-logk),
                log_ratio=logk-est,local_log_ratio=normalized-pref,
                local_log_C=normalized,r2=(p["tr"]-rt)/z**2,p2=(p["tp"]-rt)/z**2)

def pos(c,floor):
    q=Box.rounded(c)
    def rule(a):
        m=a[0].lo-int(np.ceil(floor*S))
        if m>0:
            return 1,m
    return prove([q],rule)


def momentum(D,dx,m,n):
    k=np.arange(n+1)*np.pi/n
    raw=[band(d,D,dx,k) for d in nodes(m,*DOMAIN)]
    E=coeff(np.array([r[1] for r in raw]))
    B=coeff(np.array([r[2] for r in raw]))
    # z=(1-cos k)/2. Test (B(0)-B(k))/z over the entire band.
    def divided(p):
        u=-p.copy()
        u[0]+=line(p,1.,0)
        return np.polynomial.chebyshev.chebdiv(u,[.5,-.5])[0]
    v=np.zeros_like(B[:,:-1])
    for i,t in enumerate(B):
        q=divided(t)
        v[i,:len(q)]=q
    c=np.polynomial.chebyshev.chebvander(nodes(n,.875,1.),n)
    q=E@coeff_one(c).T
    q[0,0]-=.61
    cert={"decrease":pos(v,.05),"gap":pos(-q,0.)}
    print(D,m,n,list(cert.values()),flush=True)
    return dict(D=D,dx=dx,m=m,n=n,E=E.tolist(),B=B.tolist(),divided=v.tolist(),
                gap_margin=(-q).tolist(),proof=cert)


def coeff_one(c):
    from ft_tc_threshold_ritz import transform
    return transform(c,0)


def run():
    info=data_source(CODE,[BPATH])
    bands=read_band()
    b=[fit(a["steps"][-1]["raw"],"B",a["bounds"]) for a in bands]
    center=roots(b[0])[0]
    proofs=[pos(b[0].deriv().coef,1.)]+[pos(v.coef,.001) for v in b[1:]]
    check(b[0](.1476930)<0<b[0](.1476931),"root bracket")
    motion=[momentum(*s) for s in ((6,.00045,8,32),(9,.0004,12,48),(12,.00035,16,64))]
    for p,q in zip(motion,motion[1:]):
        u,v=np.array(p["divided"]),np.array(q["divided"])
        q["change"]=np.sum(abs(v-np.pad(u,((0,len(v)-len(u)),(0,v.shape[1]-u.shape[1])))))
    limits_list=[limits(center,*s) for s in SETTINGS]
    for z in limits_list:
        print([z[k] for k in ("A","C","local_C","r1","r2","p2")],flush=True)
    vals=[]
    for d in SAMPLES:
        for D,N,dx in ((8,96,.00045),(12,160,.00035)):
            r=compare(center,limits_list[-1],d,D,N,dx)
            vals.append(r)
            print(d,D,r["prediction"]["log10_K"],r["log_ratio"],r["local_log_ratio"],flush=True)
    check(info==data_source(CODE,[BPATH]),"input changed")
    return dict(**info,passed=True,momentum=motion,center=center,b_proofs=proofs,
                limits=limits_list,comparisons=vals,
                scope="Activated expansion on the uniform tangent band. Conditional on "
                "spectral isolation, dilute weights, and absence of global preemption.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
