"""Two physical thermal tricritical thresholds: jumps, latent heat and spinodal lag.

The optimization is over the controlled infinite-chain free energy. Leading and
next terms are predictions checked AFTER locating coexistence, never fit inputs.
"""
import argparse
from pathlib import Path

from ft_tc_scale_field import Field, D, X, BRIDGE, provenance, power
from ft_tc_bridge_thermal import cost, response, box, point
from ft_tc_enclosure import I, scaled, fmt
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_upper_join import verified


def width(a):
    return a.hi-a.lo


def mid(a):
    return I((a.lo+a.hi)//2)


def inside(a,b):
    return b.lo<=a.lo<=a.hi<=b.hi


def intersect(a,b):
    return I(max(a.lo,b.lo),min(a.hi,b.hi))


def root(v,fun,gradient,iterations=20):
    """Contract an already established unique root using the mean value theorem."""
    for _ in range(iterations):
        m=mid(v)
        d=gradient(v)
        demand(d.sign(),"unresolved slope")
        u=intersect(v,m-fun(m)/d)
        if width(u)*100>=width(v)*99:
            return u
        v=u
    return v


def ends(field,ref):
    records=[]
    for i,tag in enumerate(("T_minus","T_plus")):
        o=1-2*i
        edge=box(ref[tag])
        f=lambda t: field.at(t).f
        demand(f(I(edge.lo)).sign()==o and f(I(edge.hi)).sign()==-o, "edge orientation")
        t=root(edge,f,lambda t:field.at(t).jets[1].d)
        s=field.at(t)
        g=1/(4*s.alpha.sqrt())
        demand(inside(g,box(ref["g_upper" if not i else "g_lower"])) and
               width(t)<scaled("1e-38"),"edge accuracy")
        a,fj,vj,wj,_=s.jets
        A,A2,B,F2,V,V1,W=-a.d,-a.dd,-o*fj.d,fj.dd,vj.v,vj.d,wj.v
        demand(min(A.lo,B.lo,V.lo)>0, "degenerate edge")
        # tau = orientation*(Tc-Tj), delta=orientation*(gj-g).
        p=B/(2*V)
        q=-(F2/2+2*o*V1*p+3*W*p*p)/(2*V)
        u=V*p*p
        h=-F2*p/2-o*V1*p*p-W*p*p*p
        c1=1/(8*power(g,3))
        c2=3/(16*power(g,4))
        l=c1/A
        n=o*(c2-(A2/2+u)*l*l)/A
        y=p*l
        z=p*n+q*l*l
        # Each observable is A delta^power (1 + b delta + O(delta^2)).
        coeff=dict(T=t,g=g,F_T=fj.d,alpha_T=A,v=V,alpha_TT=A2,F_TT=F2,v_T=V1,w=W,
                   tau_linear=l,tau_quadratic=n,x_linear=y,x_quadratic=z,
                   A_phi=y.sqrt()/(4*g),b_phi=z/(2*y)+o/g,
                   A_Q=t*A*y,b_Q=z/y+o*l*(1/t+(A2+2*u)/A),
                   A_gap=u*l*l/A,b_gap=2*n/l+(h/u-o*A2/A)*l,
                   Q_over_phi2=16*g*g*t*A)
        records.append({k:v.pair() for k,v in coeff.items()})
    return records


def maximize(s):
    demand(s.f.hi<0 and s.rx(X).hi<0, "off first-order side")
    x=root(I(0,X.hi),s.rx,s.rxx)
    m=mid(x)
    # Mean-value form avoids first-order dependency loss at the maximum.
    gain=s.gain(m)+s.rx(x)*(x-m)
    demand(0<x.lo<=x.hi<X.lo and gain.lo>0 and not s.rx(x).sign(),"stationary field")
    return x,gain


def row(field,edges,g,i):
    a,b=[box(e["T"]) for e in edges]
    span=I(a.lo,b.hi)
    c=cost(g)
    o=1-2*i
    d=o*(box(edges[i]["g"])-g)
    demand(d.lo>0 and box(edges[1]["g"]).hi<g.lo<=g.hi<box(edges[0]["g"]).lo,
           "coupling outside pocket")
    # alpha is monotone. Bisect only to obtain a short Newton starting interval.
    z=lambda t:response(t,D).v-c
    demand(z(I(span.lo)).hi<0<z(I(span.hi)).lo,"local bracket")
    for _ in range(10):
        m=mid(span)
        y=z(m)
        if not y.sign():
            break
        span=I(span.lo,m.hi) if y.lo>0 else I(m.lo,span.hi)
    ts=root(span,z,lambda t:response(t,D).d)
    demand(width(ts)<scaled("1e-41"),"spinodal width")
    # M(T)=max_{[0,X]} R, M'(T)=R_T(T,x(T)).
    residual=lambda t:field.at(t).alpha-c+maximize(field.at(t))[1]
    # First use the uniform derivative bound; all subsequent midpoints
    # must stay strictly within the two tricritical temperatures.
    tc=ts-residual(ts)/box([".001",".004"])
    demand(a.hi<tc.lo<=tc.hi<b.lo and tc.hi<ts.lo,"coexistence bracket")
    def grad(t):
        s=field.at(t)
        return s.rt(maximize(s)[0])
    tc=root(tc,residual,grad)
    s=field.at(tc)
    x,gain=maximize(s)
    rt=s.rt(x)
    demand(rt.lo>0 and (s.alpha+gain-c).sign()==0 and
           (s.alpha-response(tc,D).v).sign()==0,"coexistence")
    phi=x.sqrt()/(4*g)
    entropy=x*rt
    heat=tc*entropy
    gap=ts-tc
    slope=-1/(8*power(g,3)*rt)
    demand(not (slope*heat+2*tc*phi*phi/g).sign(),"Clausius-Clapeyron")
    data=dict(g=g,Tc=tc,Ts=ts,delta=d,x=x,phi=phi,Q=heat,entropy=entropy,
              gap=gap,rt=rt,Tc_g=slope,gain=gain)
    rel={}
    for name,scale in (("phi",d.sqrt()),("Q",d),("gap",d*d)):
        leading=box(edges[i]["A_"+name])*scale
        improved=leading*(1+box(edges[i]["b_"+name])*d)
        entry=dict(leading=(leading/data[name]-1).pair())
        if improved.lo>0:
            entry["next"]=(improved/data[name]-1).pair()
        rel[name]=entry
    return dict(end=i,**{k:v.pair() for k,v in data.items()},relative_error=rel)


def compare_prior(rows):
    row0,= [r for r in rows if r["g"]==point(".54773").pair()]
    prior=verified(BRIDGE/"jump.json")["example"]
    sharp=verified(BRIDGE/"rings.json")["refined"]
    factors={}
    for key,ref in (("Tc",prior["T"]),("phi",prior["jump_phi"]),
                    ("gap",prior["spinodal_minus_T"]),("Q",sharp["latent_heat_per_spin"])):
        a,b=box(row0[key]),box(ref)
        demand(inside(a,b) and width(a)>0,"old bracket "+key)
        factors[key]=width(b)//width(a)
    return factors


def samples(edges):
    def label(g,i,tag):
        return I(g),i,tag
    gj=[mid(box(e["g"])).lo for e in edges]
    out=[label(scaled(".54773"),1,"prior")]
    for k in range(1,48):
        out.append(label(gj[1]+(gj[0]-gj[1])*k//48,int(k<=24),"grid"))
    # Approach both endpoints with fixed rational couplings. The actual
    # distances use the enclosed thresholds, including their uncertainty.
    for i in (0,1):
        for k in range(5,15):
            out.append(label(gj[i]-(1-2*i)*scaled("1e-"+str(k)),i,"1e-"+str(k)))
    return sorted(out,key=lambda v:v[0].lo)


def compute(folder):
    files=[folder/"field.json",folder/"window.json",BRIDGE/"jump.json",BRIDGE/"rings.json"]
    raw,window=map(verified,files[:2])
    demand(window["passed"] and box(window["delta"]).lo==D.lo and
           raw["center"]=="8" and raw["half_width"]=="0.37" and
           raw["h_radius"]==".22" and raw["log_max"]==".6" and
           raw["x_max"]==fmt(X.lo),"mismatched chart")
    chart=Field(raw)
    demand(chart.audit()==raw["audit"] and
           all(inside(box(z["Rt"]),box([".001",".004"])) for z in raw["audit"]),
           "derivative bound")
    edges=ends(chart,window["thresholds"]["example"])
    values=[]
    for g,i,tag in samples(edges):
        rec=dict(tag=tag,**row(chart,edges,g,i))
        demand(inside(g,box(window["g"])),"outside heating window")
        values.append(rec)
    demand(all(box(p["Tc"]).lo>box(q["Tc"]).hi for p,q in zip(values,values[1:])),
           "nonmonotone coexistence temperature")
    return dict(**provenance(("scale_series","scale_field","bridge_thermal","upper_join",
                     "enclosure","global_report","open_trace"),files),
                delta=fmt(D.lo),passed=True,ends=edges,rows=values,
                improvement_factors=compare_prior(values))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result=compute(args.input.resolve())
    write(args.output,result)
    print(len(result["rows"]),result["improvement_factors"])
