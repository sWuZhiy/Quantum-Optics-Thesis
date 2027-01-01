"""Static pressure on the low-field first-order window.

Thermal coordinates h and x=h^2 are unscaled in the public functions.
Internal polynomials use u=x/X. All tests check both the determinant
orientation and the moment remainder.
"""
from ft_tc_crossing_roots import (HERE,K,ORDER,K0,D,G,MID,HALF,S,I,ZERO,ONE,pt,mid,scaled,
        demand,fmt,dyn,power,power_eval,errors,load,polynomial,terms_at,verified,box,
        write,provenance)
from ft_tc_crossing_fredholm import (Fredholm,elementary_tail,inputs,series,exp,
                                     lower,upper)
from ft_tc_crossing_levels import positive
from ft_tc_crossing_roots_gauge import gauge,PI

OUT=HERE/"detect"
MOMENTS=HERE.parent/"moments"/"traces"
H0=pt(".16")
X=H0*H0
H1=pt(".75")
MLOW=K0-pt("1e-6")
SLOPE=lower(2*MLOW*H1-pt(".5"))
FAR=pt("1.5e-7")
TR=pt("5.5")
N_MIN=96
NEAR=1+pt("1e-4")
PROOF=(*("crossing_roots"+s for s in ("","_schur","_trace","_gauge","_detect_static")),
       "crossing_fredholm","crossing_levels","crossing_moments","upper_bounds","upper_join",
       "enclosure","global_report","open_trace","scale_field")
FILES=(HERE/"nodes.json.gz",HERE/"roots.json",*inputs(MOMENTS,"weak",8))


def pm(x):
    v=x.mag()
    return I(-v,v)


def mag(co):
    return I(sum(q.mag() for q in co))


def truncate(row):
    kept=row[:K+1]
    tail=row[K+1:]
    return kept+[I(sum(min(0,a.lo) for a in tail),sum(max(0,a.hi) for a in tail))]


def product(a,b):
    v=[ZERO]*(len(a)+len(b)-1)
    for i,p in enumerate(a):
        for j,q in enumerate(b):
            v[i+j]+=p*q
    return truncate(v)


def exponential(a,b,c):
    # In exp(a+b u+c u^2), terms beyond u^21 need power >=11.
    demand(K==21,"order")
    f=[a.exp(),a.exp()*b]
    for i in range(2,K+1):
        f.append((b*f[-1]+2*c*f[-2])/i)
    m=I(b.mag()+c.mag())
    demand(m.hi<S,"reference change")
    tail=power(m,11)*m.exp()*f[0]/39916800
    return f+[pm(tail)]


def add(rows):
    return [sum(col) for col in zip(*rows,strict=True)]


def signed(row,sign):
    return [lower(sign*x) for x in row]


def scaled_interval(v):
    demand(0<=v.lo==v.hi<=X.hi,"field point")
    return v/X


def prove(row,l,r,sign):
    """Q(u)>0 or Q(u)<0 on u=[l/X,r/X], allowing exact contact at zero."""
    a=lower(scaled_interval(l))
    b=upper(scaled_interval(r))
    if not a.lo and row[0].lo==row[0].hi==0:
        row=row[1:]
    return positive(signed(row,sign),a,b)


def outer(t):
    """Independent Fredholm test on [.16,.75], then a finite-ring norm tail."""
    z=Fredholm(MOMENTS,".04",t.pair()[0],jets=0)
    demand(t.lo==t.hi and SLOPE.lo>0,"tail temperature")
    cnt=positive(z.level(MLOW,H1*H1,FAR),X,H1*H1)
    def gap(x,y,depth=0):
        factor=exp(2*z.b*(FAR-MLOW*x))
        k=z.order+1
        p2=series(z.z[1][0],y)+2*power(y,k)*elementary_tail(0,2,z.b,k,y)
        if (factor*p2).hi<2*S:
            return 1
        demand(depth<14,"second root")
        m=mid((x+y)/2)
        return gap(x,m,depth+1)+gap(m,y,depth+1)
    split=gap(X,H1*H1)
    p1=series(z.field(1,0,X),X)
    demand(p1.hi<scaled(".9")+S and 2*power(pt(".9"),96).hi<(NEAR-1).lo and
           N_MIN>=96 and series(z.field(1,0,H1*H1),H1*H1).hi<TR.lo,"finite ring")
    return dict(T=t.pair(),leaves=cnt,gap=split,p1=p1.pair())


def common(model,beta):
    alias=model.alias["value"]
    radius=model.alias["max_x"]
    demand(radius.lo>X.hi and ORDER==8,"interpolation")
    row=terms_at(model,beta)
    far=pt(".7")
    l=(K0*beta*far).exp()
    q=l*dyn(beta,far)
    result=[]
    eps=[pm(alias*power(X/radius,i)) for i in range(K+1)]
    y=[power(X,i) for i in range(K+1)]
    for i,v in enumerate(row):
        j=i//3
        tail=l*power(q,j)*power(X/far,K+1)
        val=[a*b+e for a,b,e in zip(v,y,eps,strict=True)]+[pm(tail)]
        demand(all(not a.sign() for a in val[:j]),"first return order")
        result.append([ZERO]*j+val[j:])
    return result


class Static:
    def __init__(self,model,t,centre=pt(".012")):
        self.t=t
        b=t.inv()
        self.b=b
        self.terms=common(model,b)
        wt=[power_eval(row,centre/X) for row in self.terms]
        r,self.pp=polynomial([wt[i:i+3] for i in range(0,len(wt),3)])
        self.weight=[ONE,ONE,*[1+v for v in r]]
        self.f,self.e=self.poly(ZERO,ZERO,ZERO)
        # eta slope of the exact determinant. The model interpolates H independently.
        h=model.panel(b)[4]
        u=pt(".026")
        self.h=[p*power(X,i) for i,p in enumerate(h[:K+1])]
        self.h.append(pm(mag([p*power(X,i) for i,p in enumerate(h) if i>K])))
        he,_=errors(model.mid,X,u)
        self.h[0]+=he[4]
        self.limit=pt("5e-5")
        k=1+self.limit
        v=k*dyn(b,X)
        a=k/(1-v)
        n=a/(1-v)
        m=n*(1+v)/(1-v)
        self.mass=4*((1+a)*m+n*n)
        trace=sum(power(k,j+1)*mag(self.terms[3*j+l])
                  for j in range(ORDER+1) for l in (0,2))
        demand(v.hi<S and (2-trace-2*a*power(v,ORDER+1)).lo>0,"Schur orientation")

    def poly(self,a,b,c):
        """determinant bounds for exp(a+b u+c u^2) at the central multiplier."""
        active=any(v.mag() for v in (a,b,c))
        k=I(a.mag()+b.mag()+c.mag()).exp()
        q=k*dyn(self.b,X)
        demand(q.hi<S,"dynamic block")
        entries=[[],[],[]]
        traces=[]
        for j in range(ORDER+1):
            e=exponential((j+1)*a,(j+1)*b,(j+1)*c) if active else None
            for i in range(3):
                v=self.terms[3*j+i]
                entries[i].append(product(v,e) if active else v)
            if j>=2:
                traces.append([(x+y)*self.pp[j-2] for x,y in
                               zip(entries[0][-1],entries[2][-1])])
        def summed(col,level):
            row=[-sum(v*w for v,w in zip(vals,self.weight)) for vals in zip(*col)]
            row[0]+=level
            return row
        m,t,r=[summed(col,int(i!=1)) for i,col in enumerate(entries)]
        det=[x-y for x,y in zip(product(m,r),product(t,t))]
        if not a.mag():
            demand(not det[0].sign(),"D(0)")
            det[0]=ZERO
        rem=[v*q/(1-q) for v in add(traces)]
        demand((m[0]+r[0]-mag(m[1:])-mag(r[1:])).lo>0 and
               (mag(m)+mag(r)+mag(t)+mag(rem)).hi<4*S,"determinant majorant")
        return det,[4*x for x in rem]

    def level(self,omega,d0,c1,c2):
        """Lower/upper sign tests for D(x) vs d0+c1 x+c2 x^2."""
        a=self.b*d0
        b=self.b*(c1-(omega-1)*K0)*X
        c=self.b*c2*X*X
        det,rem=self.poly(a,b,c)
        return [p-r for p,r in zip(det,rem)],det

    def pressure(self,u):
        """beta D(x) for omega=1 at u=x/X."""
        demand(0<=u.lo<=u.hi<=S,"range")
        m=mid(u)
        f=power_eval(self.f,m)+(u-m)*power_eval([i*y for i,y in enumerate(self.f) if i],u)
        f+=pm(power_eval(self.e,u))
        h=power_eval(self.h,u)
        bound=self.limit
        for _ in range(3):
            v=h+pm(self.mass*bound)
            demand(v.hi<0,"negative derivative")
            shift=-f/v
            demand(shift.mag()<=bound.hi,"root interval")
            bound=I(shift.mag())
        return shift/(1+pm(bound))
