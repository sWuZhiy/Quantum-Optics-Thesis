"""The balanced readout near the vanishing jumps: no division by x or by a peak."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_fold_loss import (SOURCES, Family, FoldStrip, FoldSlope, Signed,
    FOLD, ZERO, ONE, I, S, scaled, fmt, point, box, pair, partials, peak, losses,
    intersect, power, shape, speed, pieces, verified, provenance, write, contiguous, demand)


def hull(values):
    return I(min(x.lo for x in values),max(x.hi for x in values))


def entropy(z):
    return z["T"]*z["Mt"]/z["M"]


def S_delta(z):
    return z["T"]*(z["M_Td"]-z["Mt"]*z["M_d"]/z["M"])/z["M"]


def sample(c,w,u,n):
    a = []
    for i in range(n):
        t = I(u.lo+(u.hi-u.lo)*i//n,u.lo+(u.hi-u.lo)*(i+1)//n)
        z = partials(c,w,t)
        k,h = shape(c,z)
        s = entropy(z)
        v = z["g"]*(t*z["St"]-s-s*s/2)/(2*t*t)
        a.append(dict(K=-z["Ptt"],K1=k,S1=z["St"],S2=h,V=speed(z),V1=v,
                      Sd=S_delta(z),Ptd=z["P_Td"]))
    return {k:hull([r[k] for r in a]) for k in a[0]}


def terminal(p,q,t,span):
    """e=(T_J-T_P)/t, where t=T_Q-T_P. K=-P_tt, r=S'_Q/S_Q."""
    k,k1,h,v,v1 = [span[x] for x in ("K","K1","S2","V","V1")]
    kp = -p["Ptt"]
    ip = intersect(k,kp+t*k1/2)
    jp = intersect(k/2,kp/2+t*k1/6)
    sq = entropy(q)
    r = q["St"]/sq
    b = intersect(jp/ip,ONE/2-t*k1/(12*ip))
    v = intersect(v,speed(p)+t*v1/2)
    Z = 1+t*r*b
    e = I(0,S)
    for _ in range(10):
        a = k1/(12*ip)+r*b*b/Z-(1-e)*(1-e)*h/(2*q["St"])
        e = intersect(e,ONE/2+t*a)
    ag = a-e*(1-e)*v1/(2*v)
    gap = Z*(r*k1/(6*ip)-h/(2*sq)+r*r*b*b*(3+2*t*r*b)/(Z*Z))
    dp = r*b/Z
    dq = dp+t*gap
    u = (e+ONE/2)*a-e*e*(1-e)*k1/(6*jp)
    y = (gap/4-dp*u)/dq
    cost = t*dp*(ONE/4+t*u)
    # Motion of T_J and C_J, by differentiating S_J first.
    sj = sq/Z
    lam = r/(ip*Z)
    dj = S_delta(q)/Z+sq*lam*(span["Ptd"]+dp*p["dPeak"])
    tj = (dj-span["Sd"])/span["S1"]
    ix = intersect(k,kp+e*t*k1/2)
    jx = intersect(k/2,kp/2+e*t*k1/6)
    cj = lam*e*(-span["Ptd"]+tj*ix-lam*e*jx*p["dPeak"])
    return dict(eta_T=e,eta_g=ONE/2+t*ag,eta_T_excess=a,eta_g_excess=ag,
                P_excess=u,Q_deficit=y,relative_cost=cost,S_joint=sj,T_d=tj,C_d=cj)


def certify(family,d,n=10):
    c,w = Signed(FoldStrip(family,d)),Signed(FoldSlope(family,d))
    p,q = [peak(c,w,key) for key in ("P","Q")]
    t = q["T"]-p["T"]
    t = I(max(0,t.lo),t.hi)
    span = sample(c,w,I(p["T"].lo,q["T"].hi),n)
    return terminal(p,q,t,span),span


def limiting(doc):
    z = {k:box(v) for k,v in doc["jets"].items()}
    d = {k:box(v) for k,v in doc["coefficients"].items()}
    r = z["S1"]/z["S"]
    u = z["K1"]/(12*z["K"])+r/4-z["S2"]/(8*z["S1"])
    v = u-z["V1"]/(8*z["V"])
    p = u-z["K1"]/(24*z["K"])
    q = z["relative_per_gap"]/4-p
    dt = d["shift_T"]
    a = (d["T_Q"]-d["minus_T_P"])/2
    b = (d["minus_g_P"]+d["minus_g_Q"])/2
    values = dict(eta_T=u*dt,eta_g=v*dt,P_excess=p*dt,Q_deficit=q*dt,
        cost=d["contrast"]/4,T_joint=a,minus_g_joint=b)
    demand(all(x.lo>0 for x in values.values()),"one-sided coefficients")
    return pair(values)


LAST = scaled(".40024")


def run(folder):
    family = Family(folder)
    files = [folder/"fold"/(n+".json") for n in ("loss","limit")]+family.files
    modules = (*SOURCES,"crossing_strip_joint_tip","crossing_strip_fold_limit")
    src = provenance(modules,files)
    data,constants = map(verified,files[:2])
    demand(data["passed"] and constants["passed"] and data["tip"]==constants["tip"],"peak limit")
    limit = limiting(constants)
    end = box(data["delta"]).hi
    cuts = [*range(LAST,end,scaled(".000002")),end]
    rows = []
    for a,b in zip(cuts,cuts[1:]):
        d = I(a,b)
        v,s = certify(family,d)
        demand(all(v[k].lo>0 for k in ("eta_T_excess","eta_g_excess","P_excess","Q_deficit"))
               and min(s[k].lo for k in ("K","V","S1"))>0 and
               max(v[k].hi for k in ("T_d","C_d"))<0,"joint order "+str(pair(v)))
        rows.append(dict(delta=d.pair(),span=pair(s),bounds=pair(v)))
    contiguous(rows,"delta",LAST,end)
    demand(src["hashes"]==provenance(modules,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=I(LAST,end).pair(),tip=data["tip"],
        limits=limit,cells=rows,scope="Final interval is restricted to d < d_fold. "
        "Temperature and coupling midpoints precede the balanced choice. "
        "C_P/4<C_joint<C_Q/4. Both ratios approach one quarter.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
