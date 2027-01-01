"""Count all normal/ordered crossings on four comparison sections.

Normalize by v=beta*m*x. At small beta all series coefficients have one
sign. In the middle the second derivative of (Z0*exp(v)-Z)/v is bounded
below. At large beta use trial displacements or separated energy minima.
"""
import argparse
import math
from pathlib import Path

from ft_tc_crossing_comparison import (
    CODE, OM, GAP, B, ONE, ZERO, I, S, pt, mid, scaled, power, exp, fmt, demand,
    box, verified, provenance, write,
)
from ft_tc_crossing_triple import jets,finite

# Degree K-1 in v. For k>K the normalized trace coefficient is positive
# and smaller than that of exp(v). All significance checks use intervals.
K=17
FACT=[math.factorial(i) for i in range(K+3)]
CAP=pt("1.5")
R=I(-S,S)


def hull(x,y):
    return I(min(x.lo,y.lo),max(x.hi,y.hi))


def positive(x):
    return I(max(0,x.lo),max(0,x.hi))


def power_eval(a,v):
    x=a[-1]
    for q in reversed(a[:-1]):
        x=x*v+q
    return x


def diff(a):
    return [i*p for i,p in enumerate(a) if i]


def pair_coefs(beta,m,gap,offset):
    """Q_k = k![v^k] times the partition function of a two-level block."""
    a=exp(-offset*beta)
    b=exp(-(offset+gap)*beta)
    q=[a+b,B*B/(m*gap)*(a-b)]
    alpha=m*beta*gap*gap/(4*B*B)
    r=B*B*beta/(4*m)
    for j in range(K):
        q.append((r*q[-2]-(2*j+1)*q[-1]/2)/alpha)
    return q


def coeff(beta,m,model,d):
    """Enclose C_k and C'_k in beta, retain their center for Newton estimates."""
    c=mid(beta)
    delta=beta-c
    v=[ZERO]*(K+1)
    db=[ZERO]*(K+1)
    if model=="one":
        h=2*d*exp(-c/2)
        hbox=2*d*exp(-beta/2)
        v[0]=ONE+h
        db[0]=-hbox/2
        for i in range(1,K+1):
            h=h*c/(2*m*(2*i-1))
            hbox=hbox*beta/(2*m*(2*i-1))
            v[i]=h
            db[i]=(i/beta-ONE/2)*hbox
    else:
        # Parameterize the exponential of the diagonal part by positive
        # dwell times. Relative variation after removal of beta^k is at
        # most exp(|delta_beta| (offset+gap)).
        for g,o in ((OM,ZERO),(GAP,d)):
            u=pair_coefs(c,m,g,o)
            shift=exp(I(delta.mag())*(g+o))
            cover=I(shift.inv().lo,shift.hi)
            w=[positive(a)*power(beta/c,i)*cover for i,a in enumerate(u)]
            for i in range(K+1):
                v[i]+=u[i]
                db[i]+=(i/beta-o-g/2)*w[i]+(g*g*m/(2*B*B))*w[i+1]
    out=[(v[0]-v[i])/FACT[i] for i in range(1,K+1)]
    rates=[(db[0]-db[i])/FACT[i] for i in range(1,K+1)]
    return out,rates,[a+b*delta for a,b in zip(out,rates)],v[0]+db[0]*delta


def guess(a):
    """Float only selects a support point. No float enters a decision."""
    p=[(i+1)*((v.lo+v.hi)/(2*S)) for i,v in enumerate(a[1:])]
    l,r=0.,1.48
    for _ in range(48):
        z=.5*(l+r)
        u=0.
        for x in reversed(p):
            u=z*u+x
        if u>0:r=z
        else:l=z
    return I(round(l*S))


def center_bound(v,z):
    demand(0<=v.lo<=v.hi<=CAP.hi,"Taylor support")
    # 0<C_j<Z0 for j>K. k-th differentiated series tail for k=0,1.
    f=I(0,(2*z*power(v,K)/FACT[K+1]).hi)
    p=I(0,(2*K*z*power(v,K-1)/FACT[K+1]).hi)
    return f,p


def try_cell(beta,m,model,d):
    a,r,c,z=coeff(beta,m,model,d)
    u=(ONE if model=="one" else B*B)*beta/(2*m)
    if u.hi>=7*S or z.lo<=0 or c[2].lo<=0:
        return None
    if c[0].lo>0 and c[1].lo>=0:
        return "normal"
    if c[0].hi<0:
        return "ordered"
    b=mid(beta)
    v=guess(a)
    f,p=center_bound(v,z)
    val=power_eval(a,v)+(beta-b)*power_eval(r,v)+f
    if val.hi<0:
        return "ordered"
    der=power_eval(diff(a),v)+(beta-b)*power_eval(diff(r),v)+p
    curvature=2*I(c[2].lo)
    if (val-I(der.mag())*I(der.mag())/(2*curvature)).lo>0:
        return "normal"
    # Constrain all constrained minimizers v>=0 using W'' >= C3 / 3.
    support=ZERO if c[1].lo>=0 else positive(v+R*(I(der.mag())/curvature))
    if support.hi>CAP.hi:
        return None
    # d_beta [Z0 - Z_j] bounded by (2*Emax+j/beta)*Z0.
    # Emax<=1.46 and beta>2, hence <=j*Z0 for j>=18.
    demand(beta.lo>2*S and d.hi<=scaled("1.13"),"tail")
    rate=power_eval(r,support)+R*(2*(K+1)*z*power(support,K)/FACT[K+1])
    if rate.lo>0:return "up"
    if rate.hi<0:return "down"
    return None


def thermal(beta,m,model,d,roots):
    # Classify cells left-to-right. A packet where W_min is monotone
    # can contain at most one crossing, known roots fix the count.
    todo=[(beta,0)]
    panels=[]
    deepest=0
    while todo:
        b,l=todo.pop()
        deepest=max(deepest,l)
        flag=try_cell(b,m,model,d)
        if flag is None or (flag in ('up','down') and (b.lo==beta.lo or b.hi==beta.hi)):
            demand(l<34,"thermal split")
            y=mid(b)
            todo.extend(((I(y.lo,b.hi),l+1),(I(b.lo,y.lo),l+1)))
        elif panels and panels[-1][0]==flag:
            panels[-1][1]=hull(panels[-1][1],b)
            panels[-1][2]+=1
        else:
            panels.append([flag,b,1])
    demand(panels[0][0]=="normal" and panels[-1][0]=="ordered","outer contacts")
    marks=[box(r["T"]).inv() for r in reversed(roots)]
    counter=0
    summary=[]
    for i,(label,b,count) in enumerate(panels):
        if i:demand(panels[i-1][1].hi==b.lo,"thermal join")
        if label in ("up","down"):
            a,c=panels[i-1][0],panels[i+1][0]
            demand(a in ("ordered","normal") and c in ("ordered","normal"),"packet endpoints")
            if a!=c:
                demand((label=="up")== (a=="ordered"),"direction")
                root=marks[counter]
                demand(b.lo<root.lo<=root.hi<b.hi,"known root")
                counter+=1
        elif i:
            demand(panels[i-1][0] in ("up","down"),"no gap")
        summary.append(dict(beta=b.pair(),shape=label,panels=count))
    demand(counter==len(marks),"full count")
    return dict(parts=summary,depth=deepest)


def hot(beta,m,model,d):
    # beta=0 to the ratio bound: successive coefficient domination.
    b2=ONE if model=="one" else B*B
    a=mid(19*m/(10*b2))
    demand((b2*a/(2*m)).hi<S,"hot tail")
    todo=[I(a.lo,beta.hi)]
    count=0
    while todo:
        b=todo.pop()
        u=b*b2/(2*m)
        v,dr,c,z=coeff(b,m,model,d)
        if u.hi<7*S and min(x.lo for x in c[:3])>0:
            count+=1
        else:
            midpt=mid(b)
            demand(b.hi-b.lo>scaled("1e-9"),"hot boundary")
            todo.extend((I(b.lo,midpt.lo),I(midpt.lo,b.hi)))
    return dict(beta_cut=a.pair(),panels=count)

def raw_energies(x,model,d):
    if model=="one":
        e=x.sqrt()
        return [(ZERO,ONE),(ONE/2-e,d),(ONE/2+e,d)]
    return [(o+g/2+sign*(g*g/4+B*B*x).sqrt(),ONE)
            for g,o in ((OM,ZERO),(GAP,d)) for sign in (-1,1)]


def trial(b,m,model,d):
    # Float trial field. Substituted only as an exact fixed-point integer.
    beta,rate,r=mid(b).lo/S,m.lo/S,d.lo/S
    def value(x):
        if model=="one":
            return math.exp(-beta*rate*x)*(1+2*r*math.exp(-beta/2)*math.cosh(beta*math.sqrt(x)))
        return sum(math.exp(-beta*(o+g/2+rate*x+sign*math.sqrt(g*g/4+.64*x)))
                for g,o in ((1.46,0.),(.17,r)) for sign in (-1,1))
    x=max((1.07*.90**k for k in range(104)),key=value)
    l,h=.78*x,1.23*x
    for _ in range(26):
        a,c=(2*l+h)/3,(l+2*h)/3
        if value(a)<value(c):l=a
        else:h=c
    return I(round((l+h)*.5*S))


def below(tmin,tmax,m,model,d):
    todo=[hull(tmin,tmax).inv()]
    times=[]
    while todo:
        b=todo.pop()
        x=trial(b,m,model,d)
        forces=[(v,-f) for v,f in raw_energies(ZERO,model,d)]
        forces.extend((v+m*x,f) for v,f in raw_energies(x,model,d))
        c=mid(b)
        center=sum(f*exp(-c*v) for v,f in forces)
        der=sum(-v*f*exp(-b*v) for v,f in forces)
        if (center+(b-c)*der).lo>0:
            times.append(dict(beta=b.pair(),x=x.pair()))
        else:
            demand(b.hi-b.lo>scaled("1e-12"),"ordered trial")
            todo.extend((I(c.lo,b.hi),I(b.lo,c.lo)))
    return times


def cold_spin(m,d):
    y0=1/(2*m)
    T,x,Q,cert=finite(pt(".023"),y0*y0,m,"one",d)
    # See the separated-well estimates in the accompanying proof.
    demand(pt(".5028").hi<m.lo<=m.hi<pt(".5029").lo and d.lo==d.hi==scaled("1.13")
        and T.lo>scaled(".022") and T.hi<scaled(".024")
        and (x.sqrt()-y0).mag()<scaled(".001") and Q.lo>0,"cold coexistence")
    return dict(T=T.pair(),x=x.pair(),Q=Q.pair(),**cert)


def run(path):
    data=verified(path)
    results={}
    for model,t0,t1,t2 in (("one",".04",".30",".36"),("four",".006",".037",".044")):
        d=box(data[model]["input"])
        rows=[]
        for f in data[model]["sections"]:
            m=box(f["m"])
            sec={}
            if model=="one":
                sec.update(cold=cold_spin(m,d),count=4)
            else:
                x=B*B/(4*m*m)-GAP*GAP/(4*B*B)
                gain=-(d+GAP/2-B*B/(2*m)+m*x)
                demand(x.lo>0 and exp(gain/pt(t0)).lo>4*S,"cold four-level root exclusion")
                sec.update(trial=x.pair(),gain=gain.pair(),count=3)
            sec.update(warm=below(pt(t0),pt(t1),m,model,d),
                       middle=thermal(hull(pt(t1),pt(t2)).inv(),m,model,d,f["points"]),
                       hot=hot(1/pt(t2),m,model,d),m=m.pair(),cut=[t0,t1,t2])
            rows.append(sec)
            print(model,sec["count"],len(sec["warm"]),len(sec["middle"]["parts"]),
                  sum(u["panels"] for u in sec["middle"]["parts"]),flush=True)
        results[model]=rows
    return dict(**provenance((*CODE,"crossing_triple","crossing_count"),[path]),
                passed=True,**results,scope="Exact count of normal-to-ordered contacts at T>0 "
                 "on four specified sections, not of ordered-to-ordered transitions.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--triple",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    write(args.output,run(args.triple.resolve()))
