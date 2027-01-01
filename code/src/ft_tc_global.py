"""Uniform global-onset test by Schur complement and three-site periodic trace."""
from ft_tc_enclosure import I, S, ZERO, ONE, scaled, fmt
from ft_tc_open_trace import short_trace, demand, XMAX
from ft_tc_sextic_box import sextic_box


class P:
    """Taylor coefficients 0..d-1 with interval remainder at d on [0,XMAX]."""
    def __init__(self, terms):
        self.t=terms

    def __neg__(self):
        return P([-v for v in self.t])

    def __add__(self, other):
        if isinstance(other,P):
            return P([u+v for u,v in zip(self.t,other.t,strict=True)])
        return P([self.t[0]+other,*self.t[1:]])

    __radd__=__add__

    def __sub__(self,other):
        return self+(-other)

    def __rsub__(self,other):
        return -self+other

    def __mul__(self,other):
        if not isinstance(other,P):
            return P([v*other for v in self.t])
        d=len(self.t)-1
        demand(len(other.t)==d+1,"inconsistent series degrees")
        lo=[0]*(2*d+1)
        hi=lo.copy()
        for i,u in enumerate(self.t):
            a,b=u.lo,u.hi
            if a==b==0:
                continue
            for j,v in enumerate(other.t):
                c,e=v.lo,v.hi
                if c==e==0:
                    continue
                if a>=0 and c>=0:
                    lo[i+j]+=a*c
                    hi[i+j]+=b*e
                else:
                    ends=(a*c,a*e,b*c,b*e)
                    lo[i+j]+=min(ends)
                    hi[i+j]+=max(ends)
        # Horner reduction of all powers above d into the remainder.
        for i in range(2*d,d,-1):
            lo[i-1]+=min(0,XMAX*lo[i])
            hi[i-1]+=max(0,XMAX*hi[i])
        return P([I(lo[i]//S,-(-hi[i]//S)) for i in range(d+1)])

    __rmul__=__mul__

    def exact_zeros(self,n):
        demand(all(v.lo<=0<=v.hi for v in self.t[:n]),"zero coefficient mismatch")
        return P([ZERO]*n+self.t[n:])

    def interval(self,x,skip=0):
        result=self.t[-1]
        for v in self.t[-2:skip-1:-1] if skip else self.t[-2::-1]:
            result=result*x+v
        return result


def exponential(z,d):
    demand(0<z.lo<=z.hi,"bad exponential")
    vals=[ONE]
    for i in range(1,d+1):
        vals.append(vals[-1]*z/i)
    v=z*XMAX/(d+1)
    demand(v.hi<S,"exp tail")
    vals[-1]=I(vals[-1].lo,(vals[-1]/(1-v)).hi)
    return P(vals)


def sym(a,b,c):
    return [[a,b],[b,c]]


def times(u,v):
    return [[u[i][0]*v[0][j]+u[i][1]*v[1][j] for j in range(2)] for i in range(2)]


def ingredients(t,d,deg):
    beta=t.inv()
    j=I(-S//5)
    u,v=((-beta*(j+s*d/2)).exp() for s in (-1,1))
    w=(beta*j).exp()
    disc=((u-v)*(u-v)+4*w*w).sqrt()
    lam=(u+v+disc)/2
    gap=disc/lam
    local=sextic_box(t,d)
    a=-local["a2"]
    inv=lam.inv()
    ll=exponential(a*beta,deg)
    x=P([ZERO,ONE]+[ZERO]*(deg-1))
    const=x*0
    a0=sym(*[const+entry*inv for entry in (u,w,v)])
    gs,ms=[a0],[a0]
    factor=inv
    for n in range(1,4):
        factor=factor*inv
        g=sym(*[P(short_trace(t,d,n,ends,deg))*factor
                for ends in ((-1,-1),(-1,1),(1,1))])
        products=[times(ms[i],gs[n-i-1]) for i in range(n)]
        m=[[ (g[i][k]-sum(e[i][k] for e in products)).exact_zeros(n)
             for k in range(2)] for i in range(2)]
        ms.append(m)
        gs.append(g)
    r3=P(short_trace(t,d,3,None,deg))*inv*inv*inv
    # Compute x*V = ||D||_HS^2 / x to full degree using one extra trace order.
    f1=[P(short_trace(t,d,1,ends,deg+1))*inv*inv for ends in ((-1,-1),(1,1))]
    r2hi=P(short_trace(t,d,2,None,deg+1))*inv*inv
    trace0=(u*u+2*w*w+v*v)*inv*inv
    dd=(r2hi+trace0-(f1[0]+f1[1])*2).exact_zeros(2)
    xv=P(dd.t[1:])
    return dict(L=ll,x=x,m=ms,xv=xv,ring=ll*ll*ll-r3,local=local,
                a=a,gap=gap,beta=beta)


def schur(row,q,c,mode):
    ll,x,ms=row["L"],row["x"],row["m"]
    theta=x*c
    w=ll*(2*q)-x*(q*q)-row["xv"]
    p=ll-theta
    pp=p*p
    fact=ll-2*theta
    th2=theta*theta
    def entry(i,j):
        a,b,e,f=[mat[i][j] for mat in ms]
        C=pp*((ll if i==j else 0)-a)-fact*b-e
        return w*C-(f-2*theta*e+th2*b)*(2*q)
    g0,g1,g2=entry(0,0),entry(0,1),entry(1,1)
    det=(g0*g2-g1*g1).exact_zeros(2)
    cert=(2*q)*(2*q)*row["gap"]*row["beta"]
    a4=row["local"]["a4"]
    # The leading determinant coefficient is known exactly from a4.
    candidate=cert*a4
    overlap=I(max(candidate.lo,det.t[2].lo),min(candidate.hi,det.t[2].hi))
    det.t[2]=overlap
    if mode=="root":
        demand(not a4.sign(),"missing quartic root")
        det=det.exact_zeros(3)
        six=cert*row["local"]["a6"]
        det.t[3]=I(max(six.lo,det.t[3].lo),min(six.hi,det.t[3].hi))
    elif mode=="nonnegative":
        demand(a4.hi>=0,"empty nonnegative parameter set")
        det.t[2]=I(max(0,overlap.lo),overlap.hi)
    else:
        demand(mode=="outside" or (mode=="positive" and a4.lo>0), "wrong sign or mode")
    return dict(W=w,shift=p,trace=g0+g2,det=det)


def certify(t,d,mode="positive",h0="0",degree=40,q=None,c=None):
    """root/nonnegative apply only on the indicated a4 subset of the parameter box."""
    demand(mode in ("positive","root","nonnegative","outside"),"mode")
    demand((mode=="outside")==bool(scaled(h0)>0) and scaled(h0)>=0,"incorrect starting field")
    demand(t.lo>0 and d.lo>=0,"invalid parameters")
    q=q or ("2" if t.hi<scaled(".18") else "1.35")
    c=c if c is not None else ("1" if t.hi<scaled(".18") else ".65")
    weight,shift=I(scaled(q)),I(scaled(c))
    demand(weight.lo>0,"q must be positive")
    data=ingredients(t,d,degree)
    a=data["a"]
    demand(a.lo>0 and (mode!="root" or data["local"]["a6"].lo>0),"local response")
    checks=schur(data,weight,shift,mode)
    start=(I(scaled(h0))*I(scaled(h0))).lo
    end=(1/(4*a))
    end=(end*end).hi
    demand(0<=start<end<=XMAX*S,"field range")
    tiles=[]
    def visit(left,right,level):
        cell=I(left,right)
        ring=data["ring"].interval(cell)
        if ring.lo>0:
            tiles.append(dict(x=cell.pair(),method="periodic",lower=fmt(ring.lo)))
            return
        bounds={}
        for k,f in checks.items():
            # Drop the nonnegative x^2 term for the conditional proof.
            skip=(3 if mode in ("nonnegative","root") else 2) if k=="det" else 0
            bound=f.interval(cell,skip)
            if bound.lo<=0:
                break
            bounds[k]=fmt(bound.lo)
        else:
            tiles.append(dict(x=cell.pair(),method="schur",lower=bounds))
            return
        if level>=22:
            raise ArithmeticError(f"undecided {k}, x={cell.pair()}, bound={bound.pair()}")
        mid=(left+right)//2
        visit(left,mid,level+1)
        visit(mid,right,level+1)
    visit(start,end,0)
    edge=start
    for tile in tiles:
        a0,a1=map(scaled,tile["x"])
        demand(edge==a0<a1,"coverage gap")
        edge=a1
    demand(edge==end,"incomplete")
    return dict(T=t.pair(),delta=d.pair(),mode=mode,h0=h0,degree=degree,q=q,c=c,
                local={k:v.pair() for k,v in data["local"].items()},x_end=fmt(end),
                g_local=(1/(4*a.sqrt())).pair(),tiles=tiles)
