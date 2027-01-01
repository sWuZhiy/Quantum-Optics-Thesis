"""Fixed polynomial longitudinal paths through second and third cancellation.

Taylor coefficients are only used to prescribe Delta(s). The finite-s
coexistence and entropy follow from the certified infinite-chain transfer
response rather than the substituted univariate Taylor series.
"""
import argparse
from math import factorial
from pathlib import Path

from ft_tc_crossing_scaling import (
    pt,pm,packed,span,mid,overlap,root,power,width,FOLD,CHART,FOLDER,
    dot,table_for,L,BR,DR,XR,JET,symmetric_tail)
from ft_tc_crossing_scaling_region import (
    REGION,verify_region,INNER,side_curvature)
from ft_tc_crossing_scaling_sections import (
    SCRIPTS,find_root,cost,coupling,entry)
from ft_tc_enclosure import I, ONE, S, ZERO, fmt, scaled
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified,box

TUNED=FOLDER/"tuned.json"


class P:
    """A univariate Taylor polynomial through cubic terms."""
    def __init__(self,v):
        self.a=tuple(v)+(ZERO,)*(4-len(v))

    def __getitem__(self,k):
        return self.a[k]

    def __add__(self,q):
        if isinstance(q,P):
            return P([u+v for u,v in zip(self.a,q.a,strict=True)])
        return P([self[0]+q,*self.a[1:]])

    __radd__=__add__

    def __neg__(self):
        return P([-z for z in self.a])

    def __sub__(self,q):
        return self+(-q)

    def __mul__(self,q):
        if isinstance(q,P):
            return P([sum((self[i]*q[j-i] for i in range(j+1)),ZERO) for j in range(4)])
        return P([v*q for v in self.a])

    __rmul__=__mul__

    def inv(self):
        z=[self[0].inv()]
        for j in range(1,4):
            z.append(-z[0]*sum((self[i]*z[j-i] for i in range(1,j+1)),ZERO))
        return P(z)

    def powers(self):
        return [P([ONE]),self,self*self,self*self*self]


class Implicit:
    """Formal implicit derivatives computed by vanishing residuals."""
    def __init__(self,data):
        a=data.station(data.t,data.d)
        self.s=a
        self.c=data.constants
        raw=verified(CHART)
        alpha=[box(v) for v in raw["response"][0]]
        # Only the fourth mixed derivatives of alpha are new. Other
        # coefficients multiply x^j (j>0) and need fewer total derivatives.
        self.fourth={}
        for p in range(1,5):
            q=4-p
            row=table_for([alpha],p,q)[0]
            z=dot(row,a.arg[:len(row)])
            fac=2*(JET+2)**5*L/(XR*power(BR,p)*power(DR,q))
            demand((JET+3)**5<2*(JET+2)**5 and 4*a.q.hi<S,"fourth derivative tail")
            self.fourth[p]=z+symmetric_tail(fac,a.q,JET+1-4)

    def R(self,x,b,d,mode):
        xp,bp,dp=x.powers(),(b-self.s.beta).powers(),d.powers()
        total=P([])
        for i in range(4):
            for j in range(4-i):
                for k in range(4-i-j):
                    if mode=="Rx":
                        c=(i+1)*self.s.jet(j,k)[i+1]
                    elif mode=="Rb":
                        c=(self.fourth[j+1] if j+k==3 else self.s.jet(j+1,k)[i])
                    else:
                        raise ValueError(mode)
                    total+=xp[i]*bp[j]*dp[k]*(c/(factorial(j)*factorial(k)))
        return total

    def compose(self,terms):
        d=P([ZERO,*terms])
        tc=P([self.s.t])
        x=P([])
        unit=P([ZERO,ONE])
        for j in range(1,4):
            # R_x(Tc,0)=0, derivative -F_T. Then R_x(Tc-s,x)=0.
            a=self.R(P([]),tc.inv(),d,"Rx")[j]
            tc+=P([ZERO]*j+[a/self.c["F_T"]])
            b=self.R(x,(tc-unit).inv(),d,"Rx")[j]
            x+=P([ZERO]*j+[b/(2*self.s.C)])
        beta=(tc-unit).inv()
        mt=-beta*beta*self.R(x,beta,d,"Rb")
        for y in (self.R(P([]),tc.inv(),d,"Rx"),self.R(x,beta,d,"Rx")):
            demand(all(not z.sign() for z in y.a),"stationarity coefficient")
        return tc,x,mt


def paths(data):
    solver=Implicit(data)
    c=data.constants
    b=c["B_first"]
    a=c["linear"]
    l=c["target_quadratic"]
    z=c["zero_quadratic"]
    natural=solver.compose([a,z])[2][3]
    demand(natural.hi<0,"cubic orientation")
    k=(b-natural)/c["A_D"]
    cases={}
    for name,series,p,expected in (
            ("line",[a],2,c["natural_second"]),("quadratic",[a,l],2,b),
            ("flat",[a,z],3,natural),("cubic",[a,z,k],3,b)):
        tc,x,mt=solver.compose(series)
        demand(all(not v.sign() for v in mt.a[:p]),"lower-order cancellation")
        v=overlap(expected,mt[p])
        overlap(x[1],c["b"])
        cases[name]=dict(p=p,terms=series,tc=tc,x=x,mt=mt,value=v)
    return cases


def turn_bounds(data,t,d,slope):
    """Integrate the enclosed M_TT instead of subtracting almost equal M's."""
    sign=slope.sign()
    demand(sign,"latent heat sign")
    # |M_TT|>2 in this whole chart; inspect a segment reaching 3/2 of |M_T|.
    pad=3*slope/2
    whole=span(t,t+pad)
    window=data.at(whole,d)
    b=-window.partial()
    demand(window.s.F.hi<0 and b.lo>2*S,"same first-order branch")
    delta_turn=slope/b
    delta_other=2*delta_turn
    turn=data.at(t+delta_turn,d)
    other=data.at(t+delta_other,d)
    here=data.at(t,d)
    demand(not turn.mt.sign() and other.mt.sign()==-sign and
           not (here.value-other.value).sign(),"partner orientation")
    # 1/(8 M^(3/2)) converts the response gap to a coupling gap.
    conv=1/(8*window.value*window.value.sqrt())
    return b,conv,delta_turn,delta_other,other


def row(data,path,s):
    p,coeff,q=path["p"],path["terms"],path["value"]
    d=data.d+sum((a*power(s,j) for j,a in enumerate(coeff,1)),ZERO)
    demand((d-data.d).mag()<INNER.lo,"excess detuning")
    tc=data.change(d)
    t=tc-s
    m=data.at(t,d)
    b,conv,dm,dt,other=turn_bounds(data,t,d,m.mt)
    v=power(s,p)
    mt=m.mt/v
    demand(mt.sign()==q.sign(),"asymptotic sign")
    h=data.constants["B_first"]
    a=data.constants["alpha"]
    g=coupling(a)
    b0=data.constants["b"]
    # Form normalized quantities first: some absolute gaps are below 10^-60.
    measured=dict(mt=mt,width=dt*mt.sign()/v,
                  gap=conv*mt*mt/(2*b),P=m.P/s,Q=m.Q/(s*v),
                  Q_partner=other.Q/(s*v),
                  size_per_c=h*t/((m.x/s)*mt*mt))
    target=dict(mt=q,width=2*q*q.sign()/h,gap=g*q*q/(4*a*h),
                P=a*b0,Q=data.t*b0*q,Q_partner=-data.t*b0*q,
                size_per_c=h*data.t/(b0*q*q))
    errors={key:value/target[key]-1 for key,value in measured.items()}
    return dict(s=fmt(s.lo),sweep="entry" if mt.lo>0 else "exit",
                **packed(delta=d,Tc=tc,t=t,g=m.g,x=m.x,P=m.P,Q=m.Q,M_T=m.mt,
                         turn_minus_t=dm,partner_minus_t=dt,Q_partner=other.Q,
                         B_segment=b),scaled=packed(**measured),target=packed(**target),
                relative=packed(**errors))


def decimal_check(data,record):
    """An independently rounded experimental protocol with rational Delta,g."""
    d=mid(box(record["delta"]))
    g=mid(box(record["g"]))
    c=cost(g)
    curve=data.turn(d)
    top=data.at(curve,d)
    roots=[find_root(data,d,curve,c,side) for side in (-1,1)]
    checks=[entry(data,t,d) for t in roots]
    demand(all(r["kind"]=="I" for r in checks) and check_signs(checks)
           and roots[0].hi<curve.lo<=curve.hi<roots[1].lo and (g-top.g).lo>0,
           "rational setting did not resolve both crossings")
    return dict(s=record["s"],delta=fmt(d.lo),g=fmt(g.lo),
                **packed(Tm=curve,gap=g-top.g,W=roots[1]-roots[0]),
                start=checks[0],end=checks[1])


def check_signs(checks):
    return box(checks[0]["Q"]).lo>0>box(checks[1]["Q"]).hi


def run():
    data=verify_region()
    cases={}
    for name,path in paths(data).items():
        p=path["p"]
        begin=8 if p==3 else 6
        rows=[row(data,path,pt("1e-"+str(j))) for j in range(begin,13)]
        demand(all(box(v).mag()<scaled("1e-5") for v in rows[-1]["relative"].values()),
               "cancellation residual")
        cases[name]=dict(p=p,terms=[e.pair() for e in path["terms"]],
                         value=path["value"].pair(),rows=rows,
                         series={k:[z.pair() for z in path[k].a] for k in ("tc","x","mt")})
    rational=[decimal_check(data,cases["quadratic"]["rows"][i]) for i in (2,3,4)]
    return dict(**provenance((*SCRIPTS,"crossing_scaling_tuned"),(REGION,FOLD,CHART)),
                passed=True,cases=cases,rational=rational,
                scope="Infinite-chain first-order boundaries. A fixed Delta(s) is chosen "
                      "without fitting. Width and gap use s^p and s^(2p); Q uses s^(p+1). "
                      "The size-per-c column uses s^(2p+1) and is an asymptotic scale, "
                      "not a finite-size simulation. Rational checks specify fixed g directly.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=TUNED)
    cli=parser.parse_args()
    if cli.output.exists():
        raise FileExistsError(cli.output)
    write(cli.output,run())
