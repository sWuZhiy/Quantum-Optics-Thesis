"""Verified stationary equations for a continuum of coexistence temperatures."""
from ft_tc_descent_bounds import (B,W,D,U,NB,ND,ORDER,BASE,CODE,roots,I,S,ONE,ZERO,
    pm,pt,fmt,power,demand,sha,provenance,write,gzip,json,Path,argparse,J,TAGS,
    X,V,budget,interpolation,error,lru_cache,deriv, factorial)
from ft_tc_scale_field import dot, weights, box, scaled
from ft_tc_rectangle import derivative, contiguous
from ft_tc_scale_series import mid,intersect
from ft_tc_upper_join import verified

SET = (*CODE,"return_field","descent_field","upper_join","scale_series")
FIELD = BASE/"field"
G = I(scaled(".38"),scaled(".39"))
CORE = pt(".058")
TEMP = I(S//12,-(-2*S//9))
STEPS = (".012",".016",".020",".023",".026",".027",".028",".030",".034",".038",".042",".046",".048",".05",".051",".052",".054",".056",".058",".06",".065",".07",".074",".078",".08",".082",".085")
SIZES = [scaled(v) for v in STEPS]


from ft_tc_return_field import reduce, unit, basis, valdot, fast, optical_slope


def table():
    files = [FIELD/n for n in ("majorants.json","curves.json","curves.jsonl.gz")]
    bounds,curves = map(verified,files[:2])
    demand(bounds["passed"] and curves["passed"] and bounds["ellipses"]==budget() and curves["price_order"]==J
           and sha(files[-1])==curves["payload"],"determinant data")
    with gzip.open(files[-1],"rt",encoding="ascii") as inp:
        raw = [[[I(*v) for v in row] for row in json.loads(line)] for line in inp]
    demand(len(raw)==1+(J+1)*(ORDER+1) and all(len(row)==NB for row in raw),"shape")
    return raw,files,bounds["rows"]


class Family:
    def __init__(self):
        data,self.files,self.rows = table()
        self.curves = []
        for ix,line in enumerate(data):
            n = 6 if ix<47 else 4
            q = 52 if ix<47 else 32
            radius = ONE if ix==0 else power(X,(ix-1)%(ORDER+1))
            err = [pm(interpolation(j)/radius) for j in (0,1)]
            series = []
            p = [reduce(row,n) for row in line]
            for column in zip(*p):
                terms = []
                for j in range(3):
                    terms.append(reduce(column,q))
                    column = derivative(column)
                series.append(terms)
            self.curves.append((series,err))

    @lru_cache(maxsize=2048)
    def limits(self,k,x):
        return error(self.rows,k,I(x))

    @lru_cache(maxsize=384)
    def local(self,l,h):
        w,z,v = basis(unit((I(l,h)-B)/W))
        parts = []
        for series,err in self.curves:
            a,r = [],[]
            for line,slope,curv in series:
                dx = intersect(valdot(slope,z), valdot(slope,w)+v*valdot(curv,z))
                a.append(intersect(valdot(line,z),valdot(line,w)+v*dx))
                r.append(dx/W)
            for j,vals in enumerate((a,r)):
                parts.append((vals,derivative(vals),err[j]))
        return parts


class Section:
    def __init__(self,family,d):
        demand(G.lo<=d.lo<=d.hi<=G.hi,"longitudinal")
        self.family,self.d = family,d
        self.w,self.z,self.v = basis(unit((d-D)/U))

    def on(self,t):
        return Cell(self,t)


class Cell:
    def __init__(self,c,t):
        demand(TEMP.lo<=t.lo<=t.hi<=TEMP.hi,"temperature")
        self.b = b = intersect(t.inv(),I(9*S//2,12*S))
        self.t,self.c = t,c
        self.k0 = max(37,(8*b.lo+S-1)//S+1)
        self.k1 = max(37,(8*b.hi+S-1)//S+1)
        vals = [valdot(a,c.w)+valdot(r,c.z)*c.v+err for a,r,err in c.family.local(b.lo,b.hi)]
        self.alpha,self.ab = vals[:2]
        demand(0<self.alpha.lo and self.alpha.hi<scaled(".24") and
               (self.alpha+b*self.ab).mag()<S,"alpha range")
        self.parts = []
        for ell in range(2):
            data = vals[2+ell::2]
            self.parts.append([])
            for j in range(J+1):
                y = data[j*(ORDER+1):(j+1)*(ORDER+1)]
                if not j:
                    y = [ZERO,*y[2:]]
                else:
                    y = [ZERO]*(j-1)+y
                self.parts[-1].append(y)
        self.errs = {}

    def bounds(self,x):
        cut = next(v for v in SIZES if v>=x.hi)
        if cut not in self.errs:
            rows = [self.c.family.limits(k,cut) for k in range(self.k0,self.k1+1)]
            self.errs[cut] = {key:I(max(z[key].hi for z in rows)) for key in TAGS}
        return self.errs[cut]

    def val(self,x,v,i=0,j=0,l=0):
        demand(0<=x.lo<=x.hi<=X.hi and v.mag()<=V.lo,"scope")
        y = ZERO
        for m in range(J if v.mag() else j,j-1,-1):
            y = y*v+fast(self.parts[l][m],x,i)*(factorial(m)//factorial(m-j))
        return y+pm(self.bounds(x)[i,j,l])

FULL = I(0,V.hi)
SPAN = I(0,CORE.hi)


def cap(s):
    # The determinant divided by x is convex in x for fixed v near onset.
    gv = s.val(SPAN,FULL,0,1)
    curvature = s.val(SPAN,FULL,2)
    top = s.val(SPAN,V)
    demand(min(gv.lo,curvature.lo,top.lo)>0,"core")
    # x=0 is included by its removable limit, F(0,0)=0.
    g = s.val(ZERO,ZERO,1)
    v = I(0,min(V.hi,(power(I(max(0,-g.lo)),2)/(2*curvature*gv)).hi))
    if s.val(CORE,v,1).lo<=0:
        p = pt(".00038")
        m = pt(".05")
        # Positive tangent envelope at v=p, even if the minimum is on the edge.
        gap = s.val(m,p)-power(I(s.val(m,p,1).mag()),2)/(2*curvature)
        demand(gap.lo>0,"tighten price")
        v = I(0,min(v.hi,p.hi))
        demand(s.val(CORE,v,1).lo>0,"outside core")
    if g.lo>=0:
        return ZERO,ZERO,gv,curvature,top
    x = SPAN
    for _ in range(9):
        last = x.hi-x.lo
        m = mid(x)
        y = m-s.val(m,v,1)/s.val(x,v,2)
        x = I(max(x.lo,y.lo),min(x.hi,y.hi))
        if g.hi>=0:
            x = I(0,x.hi)
        # At a stationary minimum F(m,v*) is between 0 and C |m-x*|^2/2.
        m = mid(x)
        dev = I(0,(curvature*power(I((x-m).mag()),2)/2).hi)
        z = mid(v)
        v = intersect(v,z-(s.val(m,z)-dev)/s.val(m,v,0,1))
        if g.hi>=0:
            v = I(0,v.hi)
        if last and (x.hi-x.lo)*100>=last*99 and _>=3:
            break
    return x,v,gv,curvature,top


def outside(s,v):
    def visit(l,h,depth=0):
        w = I(l,h)
        y = s.val(w,v,1)
        if y.lo>0:
            return y.lo
        # Alternatively bound F at the midpoint plus the derivative interval.
        a=mid(w)
        low=(s.val(a,v)+y*(w-a)).lo
        if low>0:
            return low
        if depth==7:
            raise ArithmeticError("outer x "+str((s.t.pair(),w.pair(),y.pair())))
        m = (l+h)//2
        return min(visit(l,m,depth+1),visit(m,h,depth+1))
    edges = [CORE.lo,scaled(".065"),scaled(".074"),scaled(".08"),X.hi]
    return min(visit(l,h) for l,h in zip(edges,edges[1:]))


def evaluate(s,outer=True):
    x,v,gv,curvature,top = cap(s)
    r = s.alpha+v*s.t
    vb = -s.val(x,v,0,0,1)/s.val(x,v,0,1)
    p = x*r
    q = x*(v*s.t-s.b*s.ab-vb)
    data = dict(x=x,v=v,M=r,P=p,Q=q,curvature=curvature,gv=gv,top=top)
    if outer:
        data["outside"] = I(outside(s,v))
    return data
