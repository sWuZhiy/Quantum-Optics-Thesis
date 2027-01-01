"""Regular derivatives and relative signal penalties up to the upper fold."""
import argparse
from functools import lru_cache
from pathlib import Path

from ft_tc_crossing_strip_fold_peaks import MODULES, TEMP
from ft_tc_crossing_strip_fold_signed import (FoldStrip, FoldSlope, Family, FOLD, WINDOWS,
    demand, pair, fmt, point, scaled, box, I, S, root, partials, Signed, peak, bracketing,
    power, ZERO, ONE, mid)
from ft_tc_crossing_strip_shift import envelope, intersect
from ft_tc_global_report import write
from ft_tc_rectangle import contiguous
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified

SOURCES = (*MODULES,"crossing_strip_fold_signed","crossing_strip_fold_loss")


def speed(z):
    return 8*power(z["g"],3)*z["Mt"]


def shape(c,z):
    """Compute the third derivative of P and the second of S=Q/P."""
    t,x,xt,xtt = [z[k] for k in ("T","x","xt","xtt")]
    m,a,b,e = [z[k] for k in ("M","Mt","Mtt","Mttt")]
    v = c.at(t).val
    xttt = -(v(x,1,3)+3*v(x,2,2)*xt+3*v(x,3,1)*xt*xt+v(x,4)*power(xt,3)
             +3*(v(x,2,1)+v(x,3)*xt)*xtt)/v(x,2)
    kp = -(m*xttt+3*a*xtt+3*b*xt+x*e)
    s2 = 2*(b/m-a*a/(m*m))+t*(e/m-3*a*b/(m*m)+2*power(a/m,3))
    return kp,s2


def pieces(a,b,n):
    """Enclose t=(1-u)a+ub given a<=b. Exact polynomial masses of each segment."""
    for i in range(n):
        lo = ((n-i)*a.lo+i*b.lo)//n
        hi = ((n-i-1)*a.hi+(i+1)*b.hi+n-1)//n
        yield (I(lo,hi),ONE/n,(2*i+1)*ONE/(2*n*n),
               ONE*(3*n*(2*i+1)-2*(3*i*i+3*i+1))/(6*n**3))


def close(c,w,a,b,n):
    ip = iq = jp = jq = pd = qd = sp = kp = v = ZERO
    for t,p,u,s in pieces(a,b,n):
        z = partials(c,w,t)
        h,j = shape(c,z)
        ip -= p*z["Ptt"]
        iq -= p*z["Qtt"]
        jp -= (p-u)*z["Ptt"]
        jq -= u*z["Qtt"]
        kp += s*h
        sp += u*j
        pd += p*z["P_Td"]
        qd += p*z["Q_Td"]
        v += p*speed(z)
    demand(min(k.lo for k in (ip,iq,jp,jq,v))>0,"inner curvatures")
    return dict(I_P=ip,I_Q=iq,J_P=jp,J_Q=jq,dPt=pd,dQt=qd,v=v,K_prime=kp,S_second=sp)


def losses(p,q,d,avg):
    """d=T_Q-T_P, lambda_Y=d/Y_max. Valid through d=0 by continuity."""
    a,b,c,e = [avg[k] for k in ("I_P","I_Q","J_P","J_Q")]
    s = q["T"]*q["Mt"]/q["M"]
    r = q["St"]/s
    l = intersect(r/(a+r*d*c),p["St"]/b)
    h = r/(s*a)
    demand(min(k.lo for k in (r,s,l,h))>0,"peak ratios")
    cp = l*(-avg["dPt"]+q["dT"]*a-l*c*p["dPeak"])
    cq = h*(avg["dQt"]-p["dT"]*b-h*e*q["dPeak"])
    f = r*c/a
    z = 1+d*f
    diff = z*(r*avg["K_prime"]/a-avg["S_second"]/s+f*f*(3+2*d*f)/(z*z))
    out = dict(lambda_P=l,lambda_Q=h,C_P_per_gap=l*c,C_Q_per_gap=h*e,
               C_Q_minus_C_P_per_gap2=diff)
    return cp,cq,out


@lru_cache(maxsize=256)
def upper(family,value):
    c = FoldStrip(family,I(value))
    f = lambda t:c.at(t).a[1][0]
    df = lambda t:c.at(t).a[1][1]
    a,b = scaled(".1256"),TEMP.hi
    demand(f(I(a)).hi<0<f(I(b)).lo,"upper bracket")
    for _ in range(8):
        m = (a+b)//2
        s = f(I(m)).sign()
        if s<0:
            a = m
        elif s>0:
            b = m
        else:
            break
    return root(I(a,b),f,df)


def upper_box(family,d,tip):
    """Monotone upper root. Near the fold use the enclosing tip temperature."""
    limit = scaled(".40025848")
    a = box(tip["t"]) if d.hi>=limit else upper(family,d.hi)
    b = upper(family,min(d.lo,limit))
    return I(a.lo,b.hi)


def longer(c,a,b,n):
    A = B = W = ZERO
    for t,p,u,_ in pieces(a,b,n):
        z = c.arc(t)
        A -= p*z["Ptt"]
        B -= (p-u)*z["Ptt"]
        W += p*speed(z)
    demand(min(k.lo for k in (A,B,W))>0,"outer curvatures")
    return A,B,W


def compare(c,w,p,q,t,v,l,n):
    j,k = c.at(t).val,w.at(t).val
    alpha = j(ZERO)
    gs = 1/(4*alpha.sqrt())
    vs = 8*power(gs,3)*j(ZERO,0,1)
    gs_d = -8*power(gs,3)*k(ZERO)
    ps_d = -alpha*k(ZERO,1)/j(ZERO,2)
    A,B,W = longer(c,p["T"],t,n)
    U = t-p["T"]
    U = I(max(0,U.lo),U.hi)
    D = ps_d/A
    r = l*B
    s = r*v/W
    Ft,Fd = -j(ZERO,1,1),-k(ZERO,1)
    if Ft.lo>0:
        D = intersect(D,-U*Fd/Ft)
    if U.lo>0:
        r = intersect(r,(q["T"]-p["T"])/(U*U))
        s = intersect(s,(p["g"]-q["g"])/((p["g"]-gs)*U)) if p["g"].lo>gs.hi else s
    uo,vo = r*U,s*U
    tx = q["dT"]-p["dT"]-r*D+uo*p["dT"]
    gx = p["dg"]-q["dg"]+vo*(gs_d-p["dg"])-s*vs*D
    dT = D-U*q["dT"]
    dg = U*(q["dg"]-gs_d)+vs*D
    return dict(U_T_QS=dT,U_g_QS=dg,U_theta_T=tx,gap_g_theta_g=gx),dict(
        T_star=t,g_star=gs,U=U,A=A,B=B,W=W,scaled_star_dT=D,Ft=Ft,Fd=Fd,
        theta_T=uo,theta_g=vo,r=r,s=s)


def section(family,d,tip,n=12):
    c,w = Signed(FoldStrip(family,d)),Signed(FoldSlope(family,d))
    p,q = [peak(c,w,key) for key in ("P","Q")]
    t = upper_box(family,d,tip)
    dt = q["T"]-p["T"]
    dt = I(max(0,dt.lo),dt.hi)
    a = close(c,w,p["T"],q["T"],n)
    cp,cq,b = losses(p,q,dt,a)
    dr,o = compare(c,w,p,q,t,a["v"],b["lambda_P"],n)
    drift = dict(T_P=p["dT"],T_Q=q["dT"],g_P=p["dg"],g_Q=q["dg"],
                 peak_P=p["dPeak"],peak_Q=q["dPeak"],dT=q["dT"]-p["dT"],
                 dg=p["dg"]-q["dg"],contrast_P=cp,contrast_Q=cq,**dr)
    return dict(delta=d.pair(),T_P=p["T"].pair(),T_Q=q["T"].pair(),gap=dt.pair(),
                near=pair(a),far=pair(o),penalties=pair(b),derivatives=pair(drift),n=n)


def passed(row):
    return (all(box(v).sign()==(1 if k in ("T_P","g_P","g_Q") else -1)
                for k,v in row["derivatives"].items()) and
            all(box(v).lo>0 for v in row["penalties"].values()))


def prior(folder):
    """For d<=.4001 compare the original ratios directly or transport from d=.4."""
    labels = ("shift","edge-shift","upper-shift")
    ranges = []
    for name in labels:
        data = verified(folder/(name+".json"))
        span = box(data["delta"])
        contiguous(data["cells"],"delta",span.lo,span.hi)
        margins = []
        moved = 0
        if name=="edge-shift":
            end = data["anchor"]["values"]
            value = box(end["contrast_Q"])-box(end["contrast_P"])
        for r in reversed(data["cells"]):
            p,q = r["P"],r["Q"]
            test = box(q["P"])/box(p["P"])-box(p["Q"])/box(q["Q"])
            if name=="edge-shift":
                d = box(r["delta"])
                h = r["derivatives"]
                slope = box(h["contrast_Q"])-box(h["contrast_P"])
                if test.lo<=0:
                    test = intersect(test,value+slope*I(d.lo-d.hi,0))
                    moved += 1
                value += slope*I(d.lo-d.hi)
            margins.append(test.lo)
        demand(min(margins)>0,"previous penalty order")
        ranges.append(dict(delta=data["delta"],cells=len(margins),transport=moved,
                           margin=fmt(min(margins))))
    contiguous(ranges,"delta",scaled(".3985"),FOLD.lo)
    return ranges


def run(folder):
    files = [folder/"fold"/"peaks.json"]+[folder/(k+".json") for k in
            ("upper-join","shift","edge-shift","upper-shift")]
    family = Family(folder)
    files.extend(family.files)
    src = provenance(SOURCES,files)
    data,joint = map(verified,files[:2])
    demand(data["passed"] and joint["passed"] and joint["delta"]==["0.3985","0.4001"]
           and data["delta"]==FOLD.pair() and data["windows"]==pair(WINDOWS),"domain")
    previous = prior(folder)
    signed = bracketing(family)
    tip = data["tip"]["bounds"]
    d = box(tip["d"])
    demand(scaled(".40025848")<d.lo<d.hi<=FOLD.hi,"limited bracket")
    cuts = list(range(FOLD.lo,scaled(".400255"),scaled(".000005")))
    cuts += [scaled(v) for v in (".400255",".4002575",".400258",".40025848")]+[d.hi]
    rows = []
    for i,(a,b) in enumerate(zip(cuts,cuts[1:])):
        z = section(family,I(a,b),tip)
        demand(passed(z),"section "+str(z))
        rows.append(z)
        if i%5==4:
            print(i+1,flush=True)
    contiguous(rows,"delta",FOLD.lo,d.hi)
    slopes = envelope(rows)
    bounds = envelope([dict(derivatives=r["penalties"]) for r in rows])
    demand(src["hashes"]==provenance(SOURCES,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=I(FOLD.lo,d.hi).pair(),tip=tip,previous=previous,
                bracket=signed,cells=rows,derivatives=slopes,penalties=bounds,
                scope="The last slab is intersected with d < d_fold, never extrapolated "
                      "to nonpositive jumps. T_QS and g_QS derivative bounds are scaled "
                      "by T_star - T_P, as is theta_T. The theta_g slope is scaled by "
                      "g_P - g_star. C_Q > C_P all the way from .3985 to the open fold.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
