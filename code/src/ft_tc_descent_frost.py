"""Exclude a cold global photon peak by positive moments and the derivative of a short trace."""
from ft_tc_descent_frost_table import (B,W,D,U,K,NB,ND,PARAM,NAMES,ONE,ZERO,S,
    I,pm,pt,exp,power,sha,demand,provenance,write,argparse,F,json,gzip,lru_cache,Path)
from ft_tc_descent_frost_cold import FIELD, MAT, box, scaled, fmt, verified, contiguous, interval
from ft_tc_return_field import unit, reduce, basis, valdot, fast, intersect
from ft_tc_upper_bounds import tail, enclose
from ft_tc_rectangle import derivative
from ft_tc_return_bounds import poisson
from ft_tc_descent_field import SET

FOLDER = FIELD.parent/"frost"
CODE = tuple(dict.fromkeys((*NAMES,*SET,*MAT,"descent_frost")))
EDGE = pt(".08")
RADIUS = pt(".1")


def budget():
    # The zero-field root divided by exp(beta*(.2+d/2)) stays inside |z-1|<.03.
    d = pt(".30")
    b = pt("7.5")
    q = exp(-b*d)
    w2 = exp(-b*(pt(".8")+d))
    demand((pt(".03")*(pt(".97")-q)-w2).lo>0,"eigenvalue isolation")
    mag = power((2/pt(".97"))*exp(25*(pt(".16")+pt(".024"))),7)
    demand(mag.hi<10**18*S,"alias budget")
    err = tail(NB,F(4),10**18)+2*NB*tail(ND,F(32),10**18)
    return enclose(err)


def read():
    files = [FOLDER/n for n in ("table.json","table.jsonl.gz")]
    m = verified(files[0])
    demand(m["passed"] and tuple(m["settings"])==PARAM and m["K"]==K and
           m["NB"]==NB and m["ND"]==ND and m["payload"]==sha(files[1]),"table")
    with gzip.open(files[1],"rt",encoding="ascii") as stream:
        data = [[[I(*v) for v in row] for row in json.loads(line)] for line in stream]
    demand(len(data)==2*(K+1) and all(len(line)==NB for line in data),"shape")
    return data,files


class Model:
    def __init__(self):
        data,self.files = read()
        e = budget()
        self.polys = []
        for i,line in enumerate(data):
            series = []
            for col in zip(*(reduce(row,9) for row in line),strict=True):
                series.append([reduce(col,42),reduce(derivative(col),42)])
            self.polys.append((series,pm(e/power(RADIUS,i%(K+1)))))

    @lru_cache(maxsize=512)
    def beta(self,l,h):
        w,z,v = basis(unit((I(l,h)-B)/W))
        vals = []
        for terms,error in self.polys:
            a = [intersect(valdot(c,z),valdot(c,w)+v*valdot(dc,z)) for c,dc in terms]
            vals.append((a,error))
        return vals

    def series(self,d,b):
        w,z,v = basis(unit((d-D)/U))
        coeff = [valdot(a,z)+e for a,e in self.beta(b.lo,b.hi)]
        return coeff[:K+1],coeff[K+1:]


@lru_cache(maxsize=20000)
def tail_derivative(b,x,j):
    # (U_n-1)/(n*beta*x) beyond degree K in U. Uniform in 6 <= n <= 7.
    rate = 7*I(b)*(1/(4*pt(".38"))+1/(4*pt("1.18")))
    # Tr L^n sum of positive coefficients. The independent spin argument costs
    # (1+exp(-beta*d))^n < 2, even at beta=12.
    return 2*poisson(rate,K,I(x),j)*rate/((K+1)*72)


def evaluate(a,x,b,j=0):
    rem = tail_derivative(b.hi,x.hi,j)
    term = (1,-1,2)[j]*a[0]/power(x,j+1)
    return fast(a[1:],x,j)+term+pm(rem)


def certificate(model,d,b,t,threshold,debug=False):
    demand(b.lo>=12*S and b.hi<=20*S and pt(".025").lo<t.lo<=t.hi<threshold.lo<EDGE.hi
           and d.lo>=scaled(".38") and d.hi<=scaled(".39"),"bounds")
    a,diff = model.series(d,b)
    q = evaluate(a,t,b)
    y = 7*b*t*q
    p = evaluate(diff,t,b)+pm(tail_derivative(b.hi,t.hi,0))
    # (1+y)^(6/7) >= 1 + (6/7)y - 0.065 y^2 on the checked domain.
    demand(y.mag()<scaled(".001"),"Taylor")
    eps = (6*b*t*p+pt(".065")*y*y)/pt(".999")
    demand(eps.hi>=0,"moment ordering")
    # a2 <= 2^(-1/7) < .91. Improve from sum a_i^6(1-a_i).
    r = pt(".91")
    for candidate in (".12",".08",".06",".05",".04",".03",".02",".01"):
        k = pt(candidate)
        if ((1-r)*power(k,6)).lo>eps.hi:
            r = k
    loss = r/(1-r)*I(eps.hi)
    demand(loss.hi<S,"lower root")
    price = loss/(1-loss)/(7*b*t)
    # Upper bound log-trace slope on [t,edge]. A negative quadratic
    # coefficient improves the local linear bound after integration.
    full = I(t.lo,EDGE.hi)
    z = 7*b*full*evaluate(a,full,b)
    demand(z.mag()<scaled(".05"),"log")
    first = I(evaluate(a,t,b,1).hi)
    second = I(evaluate(a,full,b,2).hi)
    u = threshold-t
    cost = (first+second*u/2)*u/(1+I(z.hi))
    corr = u*I(max(0,first.hi))*(1/(1+I(z.lo))-1/(1+I(z.hi)))
    margin = -cost-corr-price
    if debug:
        return [v.hi/S for v in (y,p,eps,r,price,first,second,cost,corr,margin)]
    demand(second.hi<0 and (first+second*u).hi<0 and margin.lo>0,
           "not separated "+str((d.pair(),b.pair(),[v.hi/S for v in (price,first,second,cost,corr)])))
    return dict(beta=b.pair(),epsilon=fmt(eps.hi),r=fmt(r.hi),loss=fmt(price.hi),
                first=fmt(first.hi),second=fmt(second.hi),reserve=fmt(margin.lo))


def run():
    model = Model()
    path = FOLDER/"cold.json"
    files = [*model.files,path,FIELD/"cover.json"]
    info = provenance(CODE,files)
    ref,cover = map(verified,files[-2:])
    demand(ref["passed"] and cover["passed"] and box(cover["T"]).lo*12<=S,"seam")
    rows = []
    for i,row in enumerate(ref["rows"]):
        t,w = (interval(F(row[k])) for k in ("trial","threshold"))
        def cut(l,r,j=0):
            try:
                return [certificate(model,box(row["delta"]),I(l,r),t,w)]
            except ArithmeticError:
                if j>=9:
                    raise
                m=(l+r)//2
                return cut(l,m,j+1)+cut(m,r,j+1)
        bands = cut(12*S,20*S)
        contiguous(bands,"beta",12*S,20*S)
        rows.append(dict(delta=row["delta"],bands=bands))
        if i%50==0:
            print(i,len(bands),flush=True)
    contiguous(rows,"delta",scaled(".38"),scaled(".39"))
    demand(info==provenance(CODE,files),"source drift")
    return dict(**info,passed=True,rows=rows,alias=budget().pair(),
                scope="Optical readout at .12 exceeds all readings for beta >= 12.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",required=True,type=Path)
    write(ap.parse_args().output,run())
