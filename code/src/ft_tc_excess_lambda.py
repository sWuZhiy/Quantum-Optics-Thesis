"""Hayn--Brandes Lambda model, Fig. 8 field ratio. Fixed-point checks."""
import argparse
from collections import Counter
import hashlib
import json
from math import exp, log, sqrt
from pathlib import Path
import platform
import subprocess

from ft_tc_enclosure import I, ONE, S, Jet, scaled, fmt

ROOT = Path(__file__).resolve().parents[2]
W = I(scaled("1.1"))
A = I(scaled(".4"))  # Delta/2-delta
HALF = ONE/2
QUARTER = ONE/4


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def orientation(k):
    # Positive iff d^2 log Z / d(u^2)^2 at u=k is positive.
    e = (-k).exp()
    q = e*e
    return (-k/5).exp()*(k-1+(k+1)*q)-1+q*q+4*k*q


def zero(a, b, f, direction, steps=60):
    def signed(y):
        v = f(I(y)).sign()
        require(v, "insufficient resolution")
        return direction*v
    require(signed(a)<0<signed(b), "signs")
    for _ in range(steps):
        m = (a+b)//2
        if signed(m)<0:
            a = m
        else:
            b = m
    return I(a,b)


def endpoints():
    # On the two narrow panels use derivatives. Elsewhere check strict signs.
    bounds = [1, "2.52", "2.54", "11.97", "11.99", 30]
    panels = []
    def classify(a,b,d,deriv,depth=0):
        require(depth<24,"orientation split")
        k = I(a,b)
        v = orientation(Jet(k,ONE)).d if deriv else orientation(k)
        if d*v.sign()>0:
            panels.append([*k.pair(),"slope" if deriv else "value",d])
        else:
            m = (a+b)//2
            classify(a,m,d,deriv,depth+1)
            classify(m,b,d,deriv,depth+1)
    roots = []
    for j,d in enumerate((-1,1,1,-1,-1)):
        a,b = map(scaled,bounds[j:j+2])
        classify(a,b,d,j%2)
        if j%2:
            k = zero(a,b,orientation,d)
            roots.append({"k":k.pair(),"T":(HALF/k).pair()})
    # Analytic tails in finite-t-excess-lambda.md.
    require((ONE*4/5).exp().hi<4*S,"hot")
    require((60*(-6*ONE).exp()+121*(-30*ONE).exp()).hi<S,"cold")
    return dict(roots=roots, cover=panels)


def state(t,x):
    # Arguments both I or both Jet. Energies measured from Delta/2.
    d = (x+QUARTER).sqrt()
    a = ((A-d)/t).exp()
    e = (-d/t).exp()
    e = e*e
    z = 1+e+a
    b = (1-e)/(2*d*z)
    bt = -(4*d*e+a*((d-A)+(d+A)*e))/(2*d*t*t*z*z)
    bx = (4*e+a*(1+e))/(4*d*d*t*z*z)-b/(2*d*d)
    energy = -d+(2*d*e+(d-A)*a)/z
    cv = (4*d*d*e+(d-A)*(d-A)*a+(d+A)*(d+A)*a*e)/(t*t*z*z)
    return z,b,bt,bx,energy,cv


def chord(t,x):
    """Has sign of x*B - p, without evaluating logarithms."""
    z,m,*_ = state(t,x)
    return ((m*x-(x+QUARTER).sqrt()+HALF)/t).exp()*state(t,I(0))[0]-z


def stationary(t,x):
    z,b,bt,bx,u,c = state(t,x)
    _,_,_,_,u0,c0 = state(t,I(0))
    require(bx.hi<0,"coexistence stability")
    q = x*b+u-u0
    mp = q/(t*x)
    xp = (mp-bt)/bx
    pp = (mp*x+b*xp)/W
    qp = q/t+c-c0+t*bt*xp
    return dict(P=x*b/W, heat=-q, P1=pp, heat1=-qp, x=x,
                g=(W/(4*b)).sqrt(), xp=xp, B=b, Bp=mp, Bt=bt, Bx=bx, C=c-c0)


def second(t,x):
    r = stationary(t,x)
    xp,m,mp = r["xp"],r["B"],r["Bp"]
    tj = Jet(t,ONE)
    _,bj,btj,_,_,cj = state(tj,Jet(x,xp))
    c0j = state(tj,Jet(I(0)))[-1]
    mpp = (r["C"]/t+(r["Bt"]-mp)*xp)/x
    xpp = (mpp-bj.dd)/r["Bx"]
    p2 = (x*mpp+2*xp*mp+xpp*m)/W
    q2 = (-r["heat1"]+r["heat"]/t)/t+cj.d-c0j.d
    q2 += (r["Bt"]+t*btj.d)*xp+t*r["Bt"]*xpp
    return p2,-q2


def at(v):
    t = I(v)
    x = zero(scaled(".001"),scaled(".2"),lambda y:chord(t,y),-1,97)
    return stationary(t,x)


def peak_bracket(a,b,name):
    ts = zero(scaled(a),scaled(b),lambda t:at(t.lo)[name+"1"],-1,28)
    return dict(T=ts.pair(), ends=[{k:v.pair() for k,v in at(u).items()}
                                  for u in (ts.lo, ts.hi)])


def suggestion(t):
    # Only to propose an x window. All decisions use fixed-point intervals.
    v = t/S
    a = exp(.4/v)
    def f(x):
        d = sqrt(.25+x)
        e = exp(d/v)
        z = a+e+1/e
        b = (e-1/e)/(2*d*z)
        return x*b/v-log(z/(a+exp(.5/v)+exp(-.5/v)))
    l,r = 0.,.2
    for _ in range(28):
        x = (l+r)*.5
        if f(x)<0:
            r = x
        else:
            l = x
    return int(x*S)


def chord_over(t,v):
    # Mean value theorem on x*B/T - log(Z/Z0), with x fixed.
    m = I((t.lo+t.hi)//2)
    x = I(v)
    _,b,bt,_,u,_ = state(t,x)
    u0 = state(t,I(0))[4]
    der = (x*bt-(x*b+u-u0)/t)/t
    z,n,*_ = state(m,x)
    return ((x*n-(x+QUARTER).sqrt()+HALF)/m+der*(t-m)).exp()*state(m,I(0))[0]-z


def check_range(t,center):
    if t.hi-t.lo>scaled(".0006"):
        return
    mid = (t.lo+t.hi)//2
    x = suggestion(mid)
    if center:
        # Two opposite signs guarantee enclosure of the unique coexistence root.
        a,b = x-(t.hi-t.lo),x+(t.hi-t.lo)
        if chord_over(t,a).lo<=0 or chord_over(t,b).hi>=0:
            return
        try:
            p2,h2 = second(t,I(a,b))
        except ArithmeticError:
            return
        if p2.hi<0 and h2.hi<0:
            return ("curvature",t.pair(),[fmt(a),fmt(b)],fmt(p2.hi),fmt(h2.hi))
        return
    # Select trial upper by the more restrictive of two height margins.
    # Values here are suggestions only.
    ref = I(max(x,scaled(".001")))
    _,b,_,_,u,_ = state(I(mid),ref)
    u0 = state(I(mid),I(0))[4]
    margin = min((scaled(".057799")-(ref*b/W).hi)//2,
                 (scaled(".017467")-(u0-u-ref*b).hi)*2)
    v = max(scaled(".012"), x+max(1,margin))
    if chord_over(t,v).hi>=0:
        return
    y = I(v)
    p_hi = y*state(I(t.lo),y)[1]/W
    tj = Jet(t,ONE)
    _,bj,_,_,uj,_ = state(tj,Jet(y))
    h_der = state(tj,Jet(I(0)))[4].d-uj.d-bj.d*y
    bq = state(I(mid),y)
    h_hi = u0-bq[4]-bq[1]*y+h_der*(t-I(mid))
    if p_hi.hi<scaled(".057799") and h_hi.hi<scaled(".017467"):
        return ("heights",t.pair(),fmt(v),fmt(p_hi.hi),fmt(h_hi.hi))


def cover():
    rows = []
    def step(a,b,center,depth=0):
        require(depth<18,("panel",fmt(a),fmt(b)))
        v = check_range(I(a,b),center)
        if v:
            rows.append(v)
            return
        m = (a+b)//2
        step(a,m,center,depth+1)
        step(m,b,center,depth+1)
    for a,b,c in [(".041",".11",False),(".11",".12",True),(".12",".198",False)]:
        step(scaled(a),scaled(b),c)
    return rows


def run():
    loc = endpoints()
    require(scaled(".041")<scaled(loc["roots"][1]["T"][0]) and
            scaled(loc["roots"][0]["T"][1])<scaled(".198"), "containment")
    peaks = {name:peak_bracket(".114",".115",name) for name in ("P","heat")}
    require(scaled(peaks["P"]["T"][1])<scaled(peaks["heat"]["T"][0]),"order")
    require(scaled(peaks["P"]["ends"][0]["P"][0])>scaled(".057799") and
            scaled(peaks["heat"]["ends"][0]["heat"][0])>scaled(".017467"),"trial")
    table = cover()
    paths = [Path(__file__).resolve(),ROOT/"code/src/ft_tc_enclosure.py"]
    return dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,
                text=True).strip(), python=platform.python_version(), seed=None, passed=True,
                hashes={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in paths}, source="10.1103/PhysRevE.95.012153, Eq. (6), Fig. 8",
                parameters=dict(Delta="1",delta=".1",omega1="1.1",omega2=".8",
                                g2_over_g2c=".2",scale=S),
                orientation=loc, peaks=peaks, counts=dict(Counter(q[0] for q in table)),
                panels=table, scope="Two-mode Lambda model only. Heat is minus T times "
                "the entropy difference (superradiant minus normal).")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    require(not args.output.exists(),"output exists")
    data=run()
    print(data["counts"], {k:v["T"] for k,v in data["peaks"].items()})
    args.output.parent.mkdir(exist_ok=True,parents=True)
    with args.output.open("x",encoding="utf-8",newline="\n") as fh:
        json.dump(data,fh,indent=2,allow_nan=False)
        fh.write("\n")
