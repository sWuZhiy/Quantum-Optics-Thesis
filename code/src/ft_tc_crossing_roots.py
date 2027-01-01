"""Root count, photon jumps and latent heats at the two finite jumps."""
import argparse
from fractions import Fraction as Fr
from pathlib import Path
from ft_tc_crossing_roots_schur import (K,ORDER,K0,D,G,MID,HALF,INPUT,SOURCES,
        S,I,ZERO,ONE,pt,mid,scaled,demand,fmt,cheb,dyn,dot,power,power_eval,enclose,
        errors,load)
from ft_tc_scaleup_field_fold import hull_intersect,provenance,write,alpha
from ft_tc_crossing_roots_cold import (CENTRES,HALFWIDTH,COLD)
from ft_tc_crossing_roots_warm import CENTRAL
from ft_tc_upper_bounds import cos_lower
from ft_tc_upper_join import verified,box

HERE=INPUT.parent


def polynomial(terms):
    """Any polynomial p(1)=1 works. Use the centre trace moments to choose p."""
    tr=[Fr(mid(row[0]+row[2]).lo,S) for row in terms[2:]]
    a=[tr[i:i+3]+[-tr[i+3]] for i in range(3)]
    for j in range(3):
        z=a[j][j]
        demand(z,"degenerate shift choice")
        a[j]=[v/z for v in a[j]]
        for i in range(3):
            if i!=j:
                a[i]=[v-a[i][j]*w for v,w in zip(a[i],a[j])]
    p=[row[-1] for row in a]+[Fr(1)]
    # Round the heuristic before squaring to keep the resulting fractions small.
    p=[Fr(round(z*10**34),10**34) for z in p]
    demand(sum(p)!=0,"polynomial at one")
    p=[z/sum(p) for z in p]
    pp=[Fr(0)]*7
    for i,v in enumerate(p):
        for j,w in enumerate(p):
            pp[i+j]+=v*w
    demand(sum(pp)==1,"normalization")
    # z^7/(1-z) = R(z) + z*p^2/(1-z).
    r=[-sum(pp[:i]) for i in range(7)]
    return list(map(enclose,r)),list(map(enclose,pp))


def terms_at(model,b):
    w=cheb((b-MID)/HALF)
    table=[dot(w,v) for v in model.terms]
    return [table[i:i+K+1] for i in range(0,len(table),K+1)]


def tighter(terms,b,x,alias,dk):
    """det(S)/x with a small positive-semidefinite geometric residual."""
    demand(x.lo>0 and x.hi<=scaled(".02"),"x")
    far=pt(".7")
    q=dyn(b,far)
    l=(K0*b*far).exp()
    eps=power(x/far,K+1)
    wt=[]
    for n in range(ORDER+1):
        err=(alias+l*power(q*l,n)*eps).hi
        shift=(-b*x*dk*(n+1)).exp()
        wt.append([(power_eval(v,x)+I(-err,err))*shift for v in terms[n*3:n*3+3]])
    r,pp=polynomial(wt)
    tr=dot(pp,[t[0]+t[2] for t in wt[2:]])
    u=dyn(b,x)
    demand(tr.hi>=0 and 0<u.lo<=u.hi<S,"variance")
    rem=(tr*u/(1-u)).hi
    a,c,d=[int(i!=1)-sum(col)-dot(r,col[2:])+I(-rem,rem)
           for i,col in enumerate(zip(*wt))]
    return (a*d-c*c)/x,I(rem)


def bracket(tlo,thi,xlo,xhi,radius):
    return I(scaled(tlo),scaled(thi)),I(scaled(xlo),scaled(xhi)),pt(radius)


ENTRY=bracket(".2068",".2071",".014",".02",".022")
EXIT=bracket(".20954",".20956",".004",".0052",".006")


def band(k,r):
    """Uniform changes in F, Fx, Fxx, Fb, H when k leaves k0."""
    x=pt(".06")
    b0,b1=MID-HALF,MID+HALF
    dk=I((k-K0).mag())
    l=(b1*x*I(max(k.hi,K0.hi))).exp()
    q=l*dyn(b1,x)
    a=l/(1-q)
    n=a/(1-q)
    n2=n*(1+q)/(1-q)
    j=4*(1+a)*n
    j2=4*((1+a)*n2+n*n)
    margin=x-r
    demand(q.hi<S and margin.lo>0,"derivative radius")
    db=pt(".44")*j2+2*r*j/(b0*margin)
    e=dk*b1*j
    terms=[e,e/margin,2*e/(margin*margin),dk*(j+b1*db),dk*b1*x*j2]
    return [I(-v.hi,v.hi) for v in terms]


def beta_bound(k):
    """Cauchy majorant on a complex beta disc for the full determinant."""
    h=pt(".5")
    x=pt(".026")
    b=MID-HALF-h
    c=MID+HALF+h
    demand(cos_lower(2*h*D/((b*D).exp()-1)).lo>0 and
           cos_lower(h*(D+pt(".8"))).lo>0,"analytic normalization")
    l=(k*c*x).exp()
    z=2*dyn(c,x)*l
    a=1+2*l/(1-z)
    demand(z.hi<S,"convergence")
    return 2*a*a/x,h


class Root:
    def __init__(self,model,domain,s,g):
        self.t,self.x,r=domain
        self.model=model
        self.s=s
        self.g=g
        self.k=1/(16*g*g)
        self.dk=self.k-K0
        top=I(self.x.hi)
        errors0,self.meta=errors(model.mid,top,r)
        self.err=[a+b for a,b in zip(errors0,band(self.k,top))]
        half=(top+r)/2
        e,_=errors(model.mid,half,r)
        self.mix_err=I((e[3]+band(self.k,half)[3]).mag())/(half-top)

    def local(self,beta):
        panel=self.model.panel(beta)
        def val(i,x):
            demand(self.x.lo<=x.lo<=x.hi<=self.x.hi,"x")
            return power_eval(panel[i],x)+self.err[i]
        u=self.x
        curvature=val(2,u)
        left,right=val(1,I(u.lo)),val(1,I(u.hi))
        demand(curvature.lo>0 and left.hi<0<right.lo,"interior minimum")
        for _ in range(6):
            m=mid(u)
            u=hull_intersect(u,m-val(1,m)/val(2,u))
        return val,u,curvature,left,right

    def monotone(self,t,level=0):
        val,u,c,a,b=self.local(t.inv())
        fb=val(3,u)
        h=val(4,self.x)
        demand(h.hi<0,"eta derivative")
        if fb.sign()==self.s:
            return [dict(T=t.pair(),x=u.pair(),Fxx=c.pair(),left=a.pair(),right=b.pair(),
                         Fbeta=fb.pair(),H=h.pair())]
        demand(level<10,"no monotonicity")
        m=mid(t).lo
        return self.monotone(I(t.lo,m),level+1)+self.monotone(I(m,t.hi),level+1)

    def minimum(self,t):
        b=t.inv()
        val,u,c,_,_=self.local(b)
        fixed=terms_at(self.model,b)
        def sample(q):
            return tighter(fixed,b,q,self.model.alias["value"],self.dk)
        def gradient(q,r):
            neighborhood=I((q-r).lo,(q+r).hi)
            bound=val(2,neighborhood)
            e=(r*I(bound.hi-bound.lo)/4).hi
            return (sample(q+r)[0]-sample(q-r)[0])/(2*r)+I(-e,e)
        r=pt("3e-8" if self.s==1 else "2e-9")
        for _ in range(2):
            q=mid(u)
            grad=gradient(q,r)
            u=hull_intersect(u,q-grad/val(2,u))
        q=mid(u)
        z,rem=sample(q)
        # F(min) >= F(q) - |F_x(q)|^2/(2 inf Fxx).
        g=I(gradient(q,r).mag())
        lower=(z-g*g/(2*c)).lo
        return I(lower,z.hi),u,rem

    def bisect(self):
        checks=self.monotone(self.t)
        lower=min((box(v["Fbeta"])*self.s).lo for v in checks)
        upper=max((box(v["Fbeta"])*self.s).hi for v in checks)
        slope=-I(lower,upper)*self.s/(self.t*self.t)
        t=self.t
        steps=[]
        for _ in range(60):
            c=mid(t)
            z,u,rem=self.minimum(c)
            val,field,_,_,_=self.local(t.inv())
            slope=hull_intersect(slope,-val(3,field)/(t*t))
            new=hull_intersect(t,c-z/slope)
            steps.append(dict(T=c.pair(),F=z.pair(),x=u.pair(),residual=rem.pair(),
                              contracted=new.pair()))
            if new.hi-new.lo >= (t.hi-t.lo)*9//10:
                break
            t=new
        return t,steps,checks

    def run(self):
        t,logs,checks=self.bisect()
        b=t.inv()
        center=mid(t)
        bc=center.inv()
        a,initial,rem=self.minimum(center)
        val,_,curv,_,_=self.local(b)
        coeff=self.model.panel(b)[3]
        d=[i*u for i,u in enumerate(coeff) if i]
        mix=I(power_eval(d,self.x).mag())+self.mix_err
        db=I((b-bc).mag())
        dx=(db*mix/curv).hi
        u=hull_intersect(self.x,initial+I(-dx,dx))
        x=mid(initial)
        major,h=beta_bound(self.k)
        r=pt("5e-9")
        demand(r.hi<h.lo,"central difference")
        def point(i):
            z=bc+r*i
            return tighter(terms_at(self.model,z),z,x,self.model.alias["value"],self.dk)[0]
        estimate=(point(1)-point(-1))/(2*r)
        e=major*r*r/h/(h*h-r*r)+2*major*db/(h*h)+mix*I((u-x).mag())
        fb=hull_intersect(estimate+I(-e.hi,e.hi),val(3,u))
        eta=val(4,u)
        q=-u*fb/eta
        stride=t.hi-t.lo
        a0=self.minimum(I(t.lo-stride))[0]
        a1=self.minimum(I(t.hi+stride))[0]
        demand(a0.sign()==self.s and a1.sign()==-self.s and q.sign()==self.s and
               eta.hi<0,"latent heat or final signs")
        return dict(T=t.pair(),x=u.pair(),P=(self.k*u).pair(),Q=q.pair(),Fbeta=fb.pair(),
                    H=eta.pair(),F_center=a.pair(),residual=rem.pair(),monotone=checks,
                    wider_test=[a0.pair(),a1.pair()],mix_bound=mix.pair(),db_tolerance=e.pair(),
                    errors={k:v.pair() for k,v in self.meta.items()},interval_Newton=logs)


def continuous(d,g):
    lo,hi=map(scaled,CENTRAL[5])
    middle=scaled(".21786")
    k=1/(16*g*g)

    def isolate(a,b,s):
        def sign(t):
            return (alpha(I(t),d).v-k).sign()
        demand(sign(a)==s and sign(b)==-s,"continuous bracket")
        while b-a>10**30:
            m=(a+b)//2
            val=sign(m)
            demand(val,"continuous precision")
            if val==s:
                a=m
            else:
                b=m
        t=I(a,b)
        derivative=alpha(t,d).d
        demand(derivative.sign()==-s,"continuous orientation")
        return dict(T=t.pair(),P=ZERO.pair(),Q=ZERO.pair(),alpha_T=derivative.pair())

    return isolate(lo,middle,-1),isolate(middle,hi,1)


def concavity(d):
    def visit(u,v,level=0):
        t=I(u,v)
        h=alpha(t,d).dd
        if h.hi<0:
            return [dict(T=t.pair(),alpha_TT=h.pair())]
        demand(level<14,"alpha concavity")
        m=(u+v)//2
        return visit(u,m,level+1)+visit(m,v,level+1)
    return visit(*map(scaled,CENTRAL[5]))


def check_reference(model):
    # The unweighted leading term is gap * beta * (k-alpha).
    checks=[]
    for t in (pt(".20685"),pt(".20815"),pt(".20955")):
        b=t.inv()
        val=model.panel(b)[0][0]
        v=(-D*b).exp()
        w=(-(D+pt(".8"))*b/2).exp()
        disc=((1-v)*(1-v)+4*w*w).sqrt()
        leading=2*disc*b*(K0-alpha(t,D).v)/(1+v+disc)
        demand((val-leading).mag()<model.alias["value"].hi,"zero-field determinant")
        checks.append(dict(T=t.pair(),F0=leading.pair(),difference=(val-leading).pair()))
    return checks


def run():
    files=[HERE/name for name in ("nodes.json.gz","warm.json","cold.json")]
    demand(all(verified(p)["passed"] for p in files[1:]),"external proof failed")
    model=load(files[0])
    refs=check_reference(model)
    records=[]
    for z in (4,5):
        d=pt(f".0{z}")
        center=CENTRES[z]
        gband=center+I(-HALFWIDTH.hi,HALFWIDTH.hi)
        if z==4:
            proof=[Root(model,t,s,gband).monotone(t[0]) for t,s in ((ENTRY,1),(EXIT,-1))]
        else:
            proof=concavity(d)
        rows=[]
        for g in (center-HALFWIDTH,center,center+HALFWIDTH):
            if z==4:
                a=Root(model,ENTRY,1,g).run()
                b=Root(model,EXIT,-1,g).run()
            else:
                a,b=continuous(d,g)
            width=box(b["T"])-box(a["T"])
            demand(width.lo>0,"width")
            rows.append(dict(g=g.pair(),entry=a,exit=b,width=width.pair()))
            print(z,g.pair()[0],a["T"][0],b["T"][0],width.pair()[0],flush=True)
        for a,b in zip(rows,rows[1:]):
            demand(box(a["entry"]["T"]).lo>box(b["entry"]["T"]).hi and
                   box(a["exit"]["T"]).hi<box(b["exit"]["T"]).lo,"wider at larger g")
        records.append(dict(delta=d.pair(),g=gband.pair(),checks=proof,sections=rows,
                            width_over_band=[rows[0]["width"][0],rows[-1]["width"][1]]))
    code=(*SOURCES,"crossing_roots","crossing_roots_cold","crossing_roots_warm",
          "upper_join")
    return dict(**provenance(code,files),passed=True,bands=records,zero_checks=refs,
                scope="Exactly two changes of normal-state global stability over T>=0. "
                      "No assertion of uniqueness of an ordered minimum inside.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
