"""Exclude *all* smaller rings for thirteen specified crossings.

This does not assume monotonicity of either observable. Bounds are for
the full photon mode, and the sizes are integers of arbitrary precision.
See manuscript/theory/finite-t-crossing-scaling-necessary.md.
"""
import argparse
from pathlib import Path

from ft_tc_crossing_scaling import pt,pm,span,power,width,packed,FOLD,CHART,FOLDER,B,BR
from ft_tc_crossing_scaling_region import REGION,verify_region,CUT
from ft_tc_crossing_scaling_quantum import (
    QUANTUM,Tight,SLACK,TAIL,CORE,one,spectral,STEP,BRIDGE,SCRIPTS)
from ft_tc_crossing_scaling_sufficient import FUTURE
from ft_tc_crossing_scaling_signed import SIGNED
from ft_tc_upper_join import verified,box
from ft_tc_enclosure import I,S,ONE,scaled,Jet
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance


DEST=FOLDER/"necessary.json"


def center_variance(beta,d):
    """First and second beta derivatives of log lambda(beta,0)."""
    b=Jet(beta,ONE)
    a=(b*d/2).exp()
    v=(-b*d/2).exp()
    l=(b/5).exp()*(a+v+((a-v)*(a-v)+4*(-4*b/5).exp()).sqrt())/2
    z=l.d/l.v
    return z,l.dd/l.v-z*z


def joins(p):
    n=S//p["sref"].lo
    demand(n in {10**9,10**10,10**11,10**12}
           and (n*p["sref"]).pair()==ONE.pair(),"design scale")
    return 2*10**16*max(1,n//(10**10))**2,27000*n**3


def small(data,p):
    lo,_=joins(p)
    # The Chernoff parameter u=min(1/5000,32/sqrt(N)) preserves the
    # one-sided peak bound uniformly over the entire beta segment.
    beta=span(p["hot"],p["cold"])+pm(pt(".0002"))
    d=p["d"]
    g=p["g"]
    trend=data.at(data.turn(d),d)
    peak=trend.value-p["m"]
    demand(data.tb.lo<=beta.inv().lo<=beta.inv().hi<=data.tb.hi
           and data.inner.lo<=d.lo<=d.hi<=data.inner.hi,"shifted segment")
    demand(peak.hi<scaled("1e-30") and p["m"].lo>scaled(".34")
           and scaled("4.6")<beta.lo<beta.hi<scaled("4.7") and scaled(".4")<g.lo<=g.hi<scaled(".43")
           and 0<d.lo<=d.hi<scaled(".06"),"norm and height")
    u0,variance=center_variance(beta,d)
    demand(u0.mag()<scaled(".23") and variance.hi<scaled(".03"),"background derivatives")
    # 2*10^3 sqrt(N) exp(.03 N u^2/2) <= exp(49). Integrate the
    # two-sided tail from 49/u to bound rms fluctuations by 51/u.
    demand(2*10**16<=lo<=2*10**20 and pt("32").exp().lo>3*10**13*S
           and 49**2+2*(49+1)<51**2,"energy fluctuation")
    beta_width=p["cold"]-p["hot"]
    slope=153*I(lo*S).sqrt()/32+2*51**2*5000**2//100000
    demand(slope.lo>65*100000*S and beta_width.lo>0,"crude small sizes")
    ratio=slope*beta_width/p["jump"]
    demand(ratio.hi<scaled(".95"),"exact Gibbs covariance")
    return dict(N=[1,lo],**packed(beta_extended=beta,peak=peak,log_derivative=u0,
                log_second=variance,abs_dY_dbeta_upper=slope,abs_Y_upper=ratio))


def global_margin(p):
    """Quantitative strengthening of the shifted Schur comparison."""
    audit=verified(REGION)["audit"]["far"]
    x,W,shift,trace,det=(box(audit[k]) for k in ("x","W","shift","trace","det"))
    demand(audit["theta"]==".65 x" and audit["q"]=="1.35" and
           x.lo==scaled(".0007") and x.hi==scaled(".54"),"Schur input")
    # All constants below are for the operator normalized by lambda(0).
    l=shift+pt(".65")*x
    gap=W/pt("2.7")
    schur=det/(trace*W*shift*shift)
    bound=(l-gap).sqrt()
    demand(min(det.lo,trace.lo,W.lo,shift.lo)>0 and
           l.hi<scaled("2.4") and gap.lo>scaled(".54")
           and bound.hi<scaled("1.4"),"block bounds")
    # ||B|| <= sqrt(||A|| ||D||) <= sqrt(L-gap). The spectral
    # distance for the full block follows by triangular congruence.
    penalty=pt(".2")*schur/(l*power(1+bound/gap,2))
    floor=I(penalty.lo)*CUT*CUT
    demand((I(schur.lo)*x*x).hi<gap.lo
           and floor.lo>scaled("5e-15"),"static loss")
    beta=span(p["hot"],p["cold"])
    h=pt(".54").sqrt()
    demand((2*(1-STEP)*p["m"]*h).lo>S//2 and beta.hi<5*S,"norm extension")
    return packed(L=l,L_minus_D_lower=gap,B_upper=bound,schur_over_x2=schur,
                  D_lower_factor=penalty,D_floor=floor)


def middle(data,p):
    lo,hi=joins(p)
    margin=global_margin(p)
    beta=span(p["hot"],p["cold"])
    T=beta.inv()
    d,m,s=p["d"],p["m"],p["sref"]
    top=data.at(span(T,p["t"]),d)
    x=I(0,CUT.hi)
    mt=I(top.mt.mag())
    diff=I((T-p["t"]).mag())*mt+STEP*m
    gap=(1+pm(STEP))*m-top.s.alpha
    C=-top.s.val(x,j=2)/2
    r=top.x
    rxt=top.s.val(x,j=1,t=1)
    demand(0<r.lo<=r.hi<(s*pt("5.1")).lo
           and top.s.F.hi<0 and gap.lo>scaled("4e-24") and mt.hi<scaled("5e-18")
           and diff.hi<scaled("1e-35") and C.lo>scaled(".16") and C.hi<scaled(".20")
           and rxt.mag()<2*S and T.hi<scaled(".22") and beta.lo>4*S
           and m.hi<scaled(".35"),"local potential")
    demand((beta-B).mag()+scaled(".01")<=BR.lo and beta.hi<scaled("4.69") and
           BRIDGE==22 and CORE==6 and (STEP-pt("1e-58")).mag()==0,"secants")
    eta=(pt("8")/lo).sqrt()*BRIDGE
    tiny=pt(".00069")
    demand(eta.hi<scaled("5e-7") and
           power(CUT.sqrt()-eta,2).lo>tiny.hi and
           (tiny*(C*power(tiny-r,2)-diff)).lo>scaled("5e-15"),
           "shifted tail")
    # Lower bound on mass from |h| <= .001 N^(-1/6).
    xmax=pt("1e-6")
    central=beta*xmax*(diff*10**28+C*power(xmax+r*30/s,2))
    demand(hi<=10**42 and central.hi<S and
           (pt(".3")*pt(".002")*pt("-1").exp()).lo>scaled("1e-4"),"central mass")
    # x > 12s implies shifted y >= .95x > 11s.
    strict=pt(".95")
    demand(power(1-eta/(12*s).sqrt(),2).lo>strict.hi and
           (strict*12).lo>11*S and 11*s.lo>2*r.hi and
           (beta*(C/4-diff/power(11*s,2))).lo>scaled(".1"),"outer moment")
    moment=power(12*s,3)*hi+2*10**7
    demand(moment.hi<2*10**9*S,"N E[x^3]")
    # |D + T x R_T| <= x(4s+x). Bound the covariance by two
    # copies of E[x^2 (4s+x)] using monotonicity of powers.
    demand((diff+C*CUT*r+T*(mt+2*r)).hi<(4*s).lo and
           (C*CUT+2*T).hi<S,"energy")
    extra=1000000
    derivative_scale=2*pt(".2")*8/power(pt(".1"),2)/pt(".01")
    demand(((derivative_scale+6)*14+5).hi<extra*S,"conditional variance")
    demand(4*S<pt(".3").lo*14 and (eta/pt(".1")).hi<S//2,"dynamic perturbation")
    L_beta=8*power(s,3)*hi+10*moment+2*CUT*extra
    L_omega=2*beta*m*CUT*CUT*hi+2*CUT*extra
    derivative=extra/(beta*lo)+pt("1e-43")
    bound=m*((p["cold"]-p["hot"])*L_beta+2*STEP*L_omega)+2*derivative
    ratio=bound/p["jump"]
    demand(ratio.hi<scaled(".95"),"middle light")
    return dict(N=[lo,hi],far=margin,**packed(beta=beta,r=r,C=C,M_T=top.mt,
                M_cost_gap_upper=diff,alpha_gap=gap,R_Tx=rxt,eta_upper=eta,
                scaled_central_upper=central,N_moment3_upper=moment,
                beta_slope_upper=L_beta,omega_slope_upper=L_omega,
                endpoint_error=derivative,abs_Y_upper=ratio))


def rescaled(data,p,beta,n,thermal,implicit):
    """Normalize on the N(120) scale, z=h/(w*sqrt(n/N)) in each well."""
    _,hi=joins(p)
    base=one(data,p,beta,[n,n],integrated=implicit)
    A,K,w0,t=(box(base[k]) for k in ("A","K","width","T"))
    s=p["sref"]
    X=p["x"]
    B1=p["b"]
    top=data.at(t,p["d"])
    r=top.x
    if thermal:
        rho=I(S//5,S)
        lower=n//5
    else:
        rho=I(hi*S//n,S//5)
        lower=hi
    scale=(1/rho).sqrt()
    w=w0*scale
    Bv=8*BRIDGE**2
    demand((Bv*ONE/(power(pt(".09"),2)*lower)).hi<power(pt("2e-13"),2).lo
           and (n*w0*w0).lo>Bv*S and
           (p["jump"]*lower).lo>10**22*S,"extended widths")
    # The same consistency inequalities hold as for one(), since
    # A_N*z_old^2 = A_n*z^2 and K_N*w_N^2 = K_n*w_n^2.
    z=pm(I(CORE*S))
    center=I(0,power(w*CORE,2).hi)
    outer_h=r.sqrt()+w*z
    outer=power(outer_h,2)
    demand(outer.hi<CUT.lo and r.sqrt().lo>2*CORE*w.hi,"window overlap")
    u=outer_h/pt(".09")
    v=pt("2e-13")
    dyn=pt(".2")*Bv*u*(u+v)/((1-u)*(1-v)*power(pt(".09"),2))
    ave=dyn.exp()*dyn*4/(pt(".3")*BRIDGE**2)
    demand(u.hi<scaled(".001") and ave.hi<scaled(".01"),"local moving factor")
    c0=-top.s.val(span(center,r),j=2)/2
    m0=c0*power(r-center,2)/(X*s*B1)-(K/A)*w0*w0/X
    c1=-top.s.val(span(outer,r),j=2)/2
    G=(2*r.sqrt()+w*z)/s.sqrt()
    u0,u1=center/X,outer/X
    m1=u1*c1*G*G/B1
    k1=rho*K*u1
    a0=A*m0
    a1=A*m1
    demand(a0.lo>30*S and a0.hi<60*S and a1.lo>120*S and
           a1.hi<220*S and k1.mag()<8*S,"rescaled wells")
    factor=(1+pm(ave))*(1+I(-TAIL.hi,0))
    mass0=factor/m0.sqrt()
    mass1=factor*k1.exp()/m1.sqrt()
    prob=1/(1+mass0/(2*mass1))
    Y=(1-prob)*u0+prob*u1+pm(SLACK)
    info=packed(beta=beta,rho=rho,base_A=A,base_K=K,local_k=k1,w=w,
                a0=a0,a1=a1,x0=u0,x1=u1,average=ave,prob=prob,Y=Y)
    if not thermal:
        demand(Y.hi<scaled(".95"),"ordered signal")
        return info
    demand((p["heat"]*lower).lo>10**18*S,"thermal floor")
    tr=t/p["t"]
    # Factor out sqrt(n/N) before taking the slope width. It is
    # independent of the sign-pairing variable within each integral.
    slope=-tr*u1*top.s.val(span(outer,r),j=1,t=1)*G/B1
    local=10**7*CORE*w+I(K.mag())*I(width(outer))/X
    diff=(2*local).exp()*I(slope.hi)*I(m1.hi)/I(m1.lo)-I(slope.lo)*(1-TAIL)
    odd=scale*diff/(2*(pt("3.14")*a1).sqrt()*(1-TAIL))
    demand(slope.lo>0 and local.hi<scaled(".01"),"ordered slope")
    divisor=lower*(beta+pm(STEP))*p["heat"]
    e0=tr*u0*top.s.val(center,t=1)/(B1*p["eps"])+pm(a0*CORE**2/divisor)
    e1=tr*u1*top.mt/(B1*p["eps"])+pm(odd)+pm((a1*CORE**2+I(k1.mag()))/divisor)
    U=(1-prob)*e0+prob*e1+pm(SLACK)
    return dict(**info,**packed(odd=odd,E0=e0,E1=e1,U=U))


def large(data,p,n,implicit,sign):
    _,hi=joins(p)
    demand(5*hi<n,"empty lower interval")
    side="hot" if sign>0 else "cold"
    left=rescaled(data,p,p[side],n,False,implicit)
    right=[rescaled(data,p,p[k],n,True,implicit) for k in ("cold","hot")]
    ratio=box(right[1]["U"])-box(right[0]["U"])
    demand(ratio.hi<scaled(".95"),"large heat")
    return dict(first=dict(N=[hi,n//5],side=side,ordered=left),
                second=dict(N=[-(-n//5),n],cold=right[0],hot=right[1],U=ratio.pair()))


def certify(data,row,implicit,future):
    p={k:box(z) for k,z in row["parameters"].items()}
    sign=p["M_T"].sign() if "M_T" in p else 1
    low,high=row["below"],row["above"]
    n,last=low["N"]
    first=high["N"][0]
    demand(sign==future["orientation"] and sign and first==future["N0"]
           and future["sref"]==row["parameters"]["sref"] and
           low["requested"][0]=="120" and box(low["U"]).hi<scaled(".95")
           and last<first,"integer cover")
    sr=small(data,p)
    mr=middle(data,p)
    lr=large(data,p,n,implicit,sign)
    return dict(sref=row["parameters"]["sref"],orientation=sign,
                first_possible=last+1,all_from=first,small=sr,middle=mr,large=lr,
                prior=[n,last])


def run():
    data=verify_region()
    data.chart=Tight()
    initial,signed,future=map(verified,(QUANTUM,SIGNED,FUTURE))
    demand(initial["passed"] and signed["passed"] and future["passed"] and
           initial["spectral"]==spectral(),"quantum inputs")
    groups={}
    cases=dict(quadratic=dict(implicit=False,rows=initial["rows"]),**signed["cases"])
    for label,case in cases.items():
        rows=case["rows"]
        matched=zip(rows,future["groups"][label],strict=True)
        groups[label]=[certify(data,v,case["implicit"],u) for v,u in matched]
    return dict(**provenance((*SCRIPTS,"crossing_scaling_tuned","crossing_scaling_quantum",
                           "crossing_scaling_signed","crossing_scaling_sufficient",
                           "crossing_scaling_necessary"),(FOLD,CHART,REGION,QUANTUM,SIGNED,FUTURE)),
                passed=True,groups=groups,
                scope="Every positive integer N < first_possible fails at least one 5% "
                      "criterion. Every N >= all_from passes both. Each bracket applies "
                      "only to the same fixed inputs as the referenced row. No "
                      "monotonicity in N assumed or claimed. Endpoints named upper "
                      "or lower enclose the corresponding comparison constant.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=DEST)
    cli=parser.parse_args()
    if cli.output.exists():
        raise FileExistsError(cli.output)
    write(cli.output,run())
