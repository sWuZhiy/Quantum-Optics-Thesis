"""Fixed coupling versus retuned coupling at the optical return."""
from ft_tc_return_witness import (NAMES,Section,Family,BASE,S,mid,verified,pt,I,ONE,box,
    contiguous,G,scaled,fmt,Path,demand,evaluate,provenance,write,argparse,pair)
from ft_tc_return_field import optical_slope
from ft_tc_excess_zero import pointwise,SOURCES

CODE = tuple(dict.fromkeys((*NAMES,*SOURCES,"excess_zero","return_response")))
LEFT,RIGHT = scaled(".132"),scaled(".142")


def response(s):
    v = evaluate(s)
    x,u,b = v["x"],v["v"],s.b
    demand(x.lo>0 and v["Q"].lo>0,"positive branch and entropy")
    k = x*x*s.val(x,u,2)/(b*v["M"]*s.val(x,u,0,1))
    demand(0<k.lo<=k.hi<S,"stiffness")
    along = optical_slope(s,v)
    entropy = b*v["Q"]
    shift = (1-k)*entropy/k
    fixed = along+shift
    demand(along.hi<0<fixed.lo,"opposite slopes")
    return dict(T=s.t,kappa=k,along=along,fixed=fixed,motion=-shift,entropy=entropy,
                P=v["P"],Q=v["Q"],g=ONE/(4*v["M"].sqrt()))


def section(f,d):
    c = Section(f,d)
    def seek(l,h,j):
        try:
            return [pair(response(c.on(I(l,h))))]
        except (ArithmeticError, ValueError):
            if j==7:
                raise
            m = (l+h)//2
            return seek(l,m,j+1)+seek(m,h,j+1)
    rows = seek(LEFT,RIGHT,0)
    contiguous(rows,"T",LEFT,RIGHT)
    return dict(delta=d.pair(),rows=rows)


def marker(f,label):
    c = Section(f,pt(label))
    z = pointwise(label)
    p0 = box(z["P0"])
    t = I(LEFT,RIGHT)
    for _ in range(16):
        a = mid(t)
        y = response(c.on(a))["P"]-p0
        if not y.sign():
            break
        t = I(a.lo,t.hi) if y.lo>0 else I(t.lo,a.hi)
    for _ in range(3):
        y = response(c.on(t))
        a = mid(t)
        p = response(c.on(a))["P"]
        v = a-(p-p0)/y["along"]
        t = I(max(v.lo,t.lo),min(v.hi,t.hi))
    y = response(c.on(t))
    demand(not (y["P"]-p0).sign(),"return outside")
    return dict(delta=label,zero=z,crossing=pair(y))


def run():
    f = Family()
    w = BASE/"field/witness.json"
    data = verified(w)
    demand(data["passed"] and all(min(map(scaled,r["margins"]))>0 for r in data["rows"]),
           "bracket")
    info = provenance(CODE,[*f.files,w])
    rows = []
    for j in range(20):
        d = I(*(G.lo+(G.hi-G.lo)*i//20 for i in (j,j+1)))
        rows.append(section(f,d))
        print(j,len(rows[-1]["rows"]),flush=True)
    contiguous(rows,"delta",G.lo,G.hi)
    markers = [marker(f,v) for v in (".39",".391",".392",".393",".394",".395")]
    demand(info==provenance(CODE,[*f.files,w]),"source change")
    return dict(**info,passed=True,delta=G.pair(),T=I(LEFT,RIGHT).pair(),rows=rows,
                markers=markers,scope="Ordered branch derivative at fixed coupling is one-sided.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    write(parser.parse_args().output,run())
