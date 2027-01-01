"""Independent one-sided coefficients for the closing peaks and their relative costs."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_fold_loss import (SOURCES, Family, FoldStrip, FoldSlope, Signed,
    ZERO, ONE, FOLD, I, pair, point, box, shape, speed, power, partials, verified,
    demand, provenance, intersect, write)
from ft_tc_crossing_strip_fold_peaks import PREVIOUS


def coefficients(family,tip):
    t,d = box(tip["t"]),box(tip["d"])
    c,w = Signed(FoldStrip(family,d)),Signed(FoldSlope(family,d))
    a = partials(c,w,t)
    demand(not any(a[k].sign() for k in ("x","xt","Pt","Qt")),"nonzero tip")
    m,b,h,j = [c.at(t).val(ZERO,0,i) for i in range(4)]
    g = 1/(4*m.sqrt())
    demand(not (g-box(tip["g"])).sign(),"onset")
    v = 8*power(g,3)*b
    R = c.at(t).val
    D = w.at(t).val
    xd = -D(ZERO,1)/R(ZERO,2)
    x2 = -R(ZERO,1,2)/R(ZERO,2)
    x3 = -(R(ZERO,1,3)+3*R(ZERO,2,1)*x2)/R(ZERO,2)
    p = -xd*m
    K = -m*x2
    K1 = -m*x3-3*b*x2
    S = t*b/m
    q = S*p
    S1 = b/m+t*(h/m-b*b/(m*m))
    S2 = 2*(h/m-b*b/(m*m))+t*(j/m-3*b*h/(m*m)+2*power(b/m,3))
    r = S1/S
    v1 = g*(t*S1-S-S*S/2)/(2*t*t)
    L = (2*p/K).sqrt()
    pt = -a["P_Td"]/a["Ptt"]
    qt = -a["Q_Td"]/a["Qtt"]
    pg = -8*power(g,3)*(D(ZERO)+pt*b)
    qg = -8*power(g,3)*(D(ZERO)+qt*b)
    dt = p*r/K
    dg = v*dt
    C = dt*r/2
    R1 = K1/(3*K)+3*r/2-S2/S1
    G = r*K1/(6*K)-S2/(2*S)+3*r*r/4
    c2 = dt*dt*G
    theta2 = dt*v1/(2*v)
    bt = C*L*K1/(3*K)
    bg = C*L*(v1/v-K1/(3*K))
    lk,ls = shape(c,a)
    direct = [(p,-a["P_d"]),(q,-a["Q_d"]),(K,-a["Ptt"]),(S*K,-a["Qtt"]),(v,speed(a)),
              (K1,lk),(S1,a["St"]),(S2,ls),(dt,pt-qt),(dg,qg-pg),(c2,C*dt*R1),
              (C,power(dt/L,2)),(bt+bg,2*dt*theta2/L)]
    demand(all(not (x-y).sign() for x,y in direct),"differential identities")
    out = dict(T_half=L,g_half=v*L,phi_center=p.sqrt(),P_max=p,Q_center=q,
               minus_T_P=pt,T_Q=-qt,minus_g_P=pg,minus_g_Q=qg,
               log_slope=r,shift_T=dt,shift_g=dg,contrast=C,theta=dt/L,
               theta_T_minus_theta_g=theta2,relative_asymmetry=dt*R1,
               contrast_Q_minus_P=c2,theta_T2_minus_cost=bt,cost_minus_theta_g2=bg)
    diag = dict(S=S,S1=S1,S2=S2,K=K,K1=K1,V=v,V1=v1,relative_per_gap=R1,
                difference_per_gap2=G)
    demand(all(k.lo>0 for k in (*out.values(),*diag.values())),"positive constants")
    return out,diag


def run(folder):
    family = Family(folder)
    files = [folder/"fold"/"peaks.json",PREVIOUS.with_name("report.json"),*family.files]
    modules = (*SOURCES,"crossing_strip_fold_limit")
    src = provenance(modules,files)
    old,report = map(verified,files[:2])
    demand(old["passed"] and report["passed"] and old["delta"]==FOLD.pair(),"scope")
    tip = old["tip"]
    out,diag = coefficients(family,tip["bounds"])
    compare = {}
    for data,keys in ((tip["legacy"],("T_half","g_half","phi_center","Q_center")),
                      (report["offsets"],("log_slope","shift_T","shift_g"))):
        for k in keys:
            compare[k] = intersect(out[k],box(data[k])).pair()
    demand(src["hashes"]==provenance(modules,files)["hashes"],"source drift")
    return dict(**src,passed=True,tip=tip["bounds"],coefficients=pair(out),
                jets=pair(diag),intersections=compare,
                scope="Positive leading coefficients for epsilon=d_fold-d -> 0+. Peak "
                    "temperature offsets use the signed directions in the field names. "
                    "Both penalties scale alike at order epsilon, their strict difference "
                    "begins at epsilon^2. The two squared geometry gaps begin at epsilon^1.5.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
