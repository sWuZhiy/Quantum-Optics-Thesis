"""Quantitative bounds valid for any choice among tied jump maxima.

Additional comparisons reuse the proved all-field stationary branch. They
tighten the inequalities; they do not assume isolated temperature extrema.
"""
from fractions import Fraction as F
from ft_tc_threshold_strip_cover import (CODE as FIRST, LEFT, RIGHT, HEAT, TEMP,
    FIELD, Family, Section, G, I, S, fmt, pt, box, scaled, evaluate, verified,
    demand, provenance, write, contiguous, Path, argparse)
from ft_tc_threshold_strip_gain import CODE as SECOND, GAIN

CODE=tuple(dict.fromkeys((*FIRST,*SECOND,"threshold_strip_contrast")))
P_END,Q_START,Q_END=map(scaled,(".14",".164",".196"))
ZONES=(("pre",P_END,RIGHT),("early",HEAT,Q_START),
       ("optical",Q_START,Q_END),("late",Q_END,TEMP.hi))


def refine(f,rows):
    d=I(box(rows[0]["delta"]).lo,box(rows[-1]["delta"]).hi)
    c=Section(f,d)
    p=min(box(a["P0"]).lo for a in rows)
    q=min(box(a["data"][2]["Q"]).lo for a in rows)
    demand(min(p,q)>0,"positive reference")
    def visit(label,l,h,level=0):
        t=I(l,h)
        try:
            a=evaluate(c.on(t),False)
            heat=label in ("early","late")
            gap=q-a["Q"].mag() if heat else p*(9 if label=="optical" else 10)-10*a["P"].hi
            if gap>0:
                return [dict(T=t.pair(),Q=a["Q"].pair(),P=a["P"].pair())]
        except (ArithmeticError,ValueError):
            pass
        if level==8:
            raise ArithmeticError(str((label,t.pair(),d.pair())))
        mid=(l+h)//2
        return visit(label,l,mid,level+1)+visit(label,mid,h,level+1)
    result={}
    for label,l,h in ZONES:
        result[label]=visit(label,l,h)
        contiguous(result[label],"T",l,h)
    return dict(delta=d.pair(),P0min=fmt(p),Qmin=fmt(q),**result)


def strips(f,reference):
    def visit(rows):
        try:
            return [refine(f,rows)]
        except ArithmeticError:
            if len(rows)==1:
                raise
            m=len(rows)//2
            return visit(rows[:m])+visit(rows[m:])
    result=[]
    for i in range(0,len(reference),10):
        result.extend(visit(reference[i:i+10]))
        if i%50==0:
            print(i,len(result),flush=True)
    contiguous(result,"delta",G.lo,G.hi)
    return result


def run():
    f=Family()
    sources=[FIELD/(key+".json") for key in
             ("grid","bounds","cold","witness","hot","far","cover","gain")]
    files=list(dict.fromkeys([*sources,*f.files]))
    info=provenance(CODE,files)
    data=[verified(path) for path in sources]
    demand(all(row["passed"] for row in data),"source pass")
    w,full,pos=data[3],data[-2],data[-1]
    for row in (w,full,pos):
        demand(row["delta"]==G.pair(),"longitudinal range")
        contiguous(row["rows"],"delta",G.lo,G.hi)
    demand(w["temperatures"]==[".12",".146",".178"] and
           full["thresholds"]["P_below"]==fmt(RIGHT) and
           full["thresholds"]["Q_above"]==fmt(HEAT) and
           LEFT<P_END<RIGHT<HEAT<Q_START<Q_END<TEMP.hi,"proof joins")
    qlower=min(box(a["data"][2]["Q"]).lo for a in w["rows"])
    demand(qlower>scaled(".000083") and all(
           box(a["data"][2]["Q"]).lo*400>3*box(a["P0"]).hi for a in w["rows"]),"heat")
    positive=min(scaled(row["fraction_lower"]) for row in pos["rows"])
    demand(positive>S*GAIN and GAIN==F(".001"),"positive fraction")
    results=strips(f,w["rows"])
    late=max(F(box(cell["P"]).hi,scaled(row["P0min"])) for row in results for cell in row["optical"])
    demand(late<F(".9"),"negative fraction")
    demand(info==provenance(CODE,files),"source drift")
    return dict(**info,passed=True,delta=G.pair(),T_P_lt=fmt(P_END),
                T_Q_open=I(Q_START,Q_END).pair(),gap_gt=fmt(Q_START-P_END),
                Qmax_ge=fmt(qlower),increase_fraction_ge=fmt(positive),
                decrease_fraction_ge=fmt(S+(-S*late.numerator//late.denominator)),
                rows=results,scope="All absolute heat maxima have Q>0. No uniqueness in T.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
