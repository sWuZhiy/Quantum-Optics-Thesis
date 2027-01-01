"""Uniform certified turn and exactly two onsets in an explicit neighborhood."""
import argparse
from pathlib import Path

from ft_tc_crossing_scaling import (
    pt,pm,packed,span,overlap,root,power,
    Chart,CHART,FOLD,FOLDER,SOURCES)
from ft_tc_enclosure import I
from ft_tc_global import ingredients,schur
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified,box

RADIUS,INNER,CUT,END = map(pt,("1e-5","5e-6",".0007",".54"))
CODES = (*SOURCES,"crossing_scaling_region","sextic_box","global")
REGION = FOLDER/"region.json"


def far(section):
    a=ingredients(section.t,section.d,32)
    # R_x(0) is an independent enclosure of -F for the same entire box.
    old=a["local"]["a4"]
    a["local"]["a4"]=overlap(old,section.F)
    b=schur(a,pt("1.35"),pt(".65"),"outside")
    y=I(CUT.lo,END.hi)
    vals={key:value.interval(y,2 if key=="det" else 0) for key,value in b.items()}
    stop=power(1/(4*section.alpha),2)
    demand(stop.hi<END.lo and min(z.lo for z in vals.values())>0,"large field exclusion")
    return dict(degree=32,q="1.35",theta=".65 x",**packed(
        x=y,F_open=old,F_tight=a["local"]["a4"],x_stop=stop,**vals))


def constants(s):
    """Independent directional coefficients at the intersection."""
    v=s.val
    A=s.alpha
    ft=-v(j=1,t=1)
    fd=-v(j=1,d=1)
    ftt=-v(j=1,t=2)
    ftd=-v(j=1,t=1,d=1)
    fdd=-v(j=1,d=2)
    ct=-v(j=2,t=1)/2
    cd=-v(j=2,d=1)/2
    tc1=-fd/ft
    tc2=-(ftt*tc1*tc1+2*ftd*tc1+fdd)/ft
    aa=v(t=1,d=2)+2*v(t=2,d=1)*tc1+v(t=3)*tc1*tc1+v(t=2)*tc2
    ap=v(t=1,d=1)+v(t=2)*tc1
    b=ft/(2*s.C)
    Bp=-v(t=2)
    B=Bp-ft*b
    bp=-v(t=2,d=1)-v(t=3)*tc1-2*b*(ftd+ftt*tc1)+2*b*b*(cd+ct*tc1)
    m3=v(t=3)+3*b*ftt-6*ct*b*b-v(j=3)*b*b*b
    eta=-B/ap
    z=aa*eta*eta/2+bp*eta+m3/2
    correction=(B-z)/ap
    # x_c(Tc-s)=b*s+e*s^2 and Q/P^2=q0+q1*s.
    e=(-ftt/2+2*ct*b+v(j=3)*b*b/2)/(2*s.C)
    q0=s.t*B/(A*A*b)
    q1=q0*(m3/(2*B)-1/s.t-e/b)
    demand(z.hi<0 and correction.lo>0 and q1.lo>0,"orientation")
    return dict(alpha=A,F_T=ft,F_D=fd,a6=s.C,alpha_TT=v(t=2),alpha_TD=v(t=1,d=1),
                Ttc_D=tc1,Ttc_DD=tc2,A_D=ap,A_DD=aa,B_first=B,B_cont=Bp,b=b,
                B_first_D=bp,M_TTT_first=m3,x_second=e,Q_over_P2=q0,ratio_s=q1,
                linear=eta,natural_second=z,zero_quadratic=-z/ap,target_quadratic=correction)


def side_curvature(u,x):
    v=u.val
    return v(x,t=2)-power(v(x,j=1,t=1),2)/v(x,j=2)


def slope_delta(u,x):
    v=u.val
    return v(x,t=1,d=1)-v(x,j=1,t=1)*v(x,j=1,d=1)/v(x,j=2)


class Domain:
    def __init__(self,chart=CHART,fold=FOLD):
        self.chart=Chart(chart)
        ref=verified(fold)
        demand(ref["passed"],"reference")
        self.t,self.d=box(ref["T"]),box(ref["delta"])
        self.tb=self.t+pm(RADIUS)
        self.db=self.d+pm(RADIUS)
        self.inner=self.d+pm(INNER)
        self.ref={k:box(v) for k,v in ref["constants"].items()}
        center=self.chart.at(self.t,self.d)
        current=constants(center)
        demand(not center.F.sign() and not center.val(t=1).sign(),"crossing residual")
        self.constants={k:(overlap(self.ref[k],z) if k in self.ref else z)
                        for k,z in current.items()}

    def station(self,t,d):
        demand(self.tb.lo<=t.lo<=t.hi<=self.tb.hi and self.db.lo<=d.lo<=d.hi<=self.db.hi,
               "outside certified field region")
        return self.chart.at(t,d)

    def at(self,t,d):
        return self.station(t,d).maximum(CUT)

    def change(self,d):
        return root(self.tb,lambda t:self.station(t,d).F,
                    lambda t:-self.station(t,d).val(j=1,t=1),1)

    def turn(self,d):
        return root(self.tb,lambda t:self.at(t,d).mt,lambda t:self.at(t,d).partial(),-1)

    def audit(self):
        u=self.station(self.tb,self.db)
        ftest=far(u)
        near=I(0,CUT.hi)
        edge=u.val(CUT,j=1)
        curv=u.val(near,j=2)
        demand(edge.hi<0 and curv.hi<0 and u.C.lo>0,"near field concavity")
        m=u.maximum(CUT)
        ft=-u.val(j=1,t=1)
        tp=-u.val(j=1,d=1)/u.val(j=1,t=1)
        ap=u.val(t=1,d=1)+tp*u.val(t=2)
        left,right=(self.station(I(a),self.db).F for a in (self.tb.lo,self.tb.hi))
        demand(left.hi<0<right.lo and min(ft.lo,tp.lo,ap.lo)>0,"unique quartic root")
        b0=-u.val(t=2)
        b1=-side_curvature(u,m.x)
        md=slope_delta(u,m.x)
        gd=md-b1*tp
        demand(b0.lo>b1.hi and min(b1.lo,md.lo,gd.lo)>0,"one-sided second derivatives")
        # At both temperature edges M<M(Tc), uniformly for |Delta-Delta*|<=INNER.
        hmin=RADIUS-tp*INNER
        amax=ap*INNER
        edge_gap=hmin*(b1*hmin/2-amax)
        demand(hmin.lo>0 and edge_gap.lo>0,"turn and both roots inside the box")
        # M_max-Mc between A^2/(2Bmax) and A^2/(2Bmin).
        m_all=span(u.alpha,m.value)
        conv=1/(8*m_all*m_all.sqrt())
        depth_first=conv*ap*ap/(2*b1)
        depth_cont=conv*ap*ap/(2*b0)
        demand(depth_first.lo>depth_cont.hi>0,"depth separation")
        return dict(far=ftest,**packed(T=self.tb,delta=self.db,delta_inner=self.inner,
                    cut=CUT,Rx_cut=edge,Rxx=curv,stationary=m.x,alpha=u.alpha,F=u.F,
                    F_left=left,F_right=right,F_T=ft,Tc_D=tp,A_D=ap,
                    B_first=b1,B_cont=b0,M_TD_first=md,G_D=gd,
                    distance=hmin,abs_A_upper=amax,M_edge_gap_lower=edge_gap,
                    g_edge_gap_lower=conv*edge_gap,depth_first=depth_first,
                    depth_cont=depth_cont,depth_ratio=depth_first/depth_cont))


def verify_region(file=REGION):
    record=verified(file)
    demand(record["passed"] and record["audit"]["cut"]==CUT.pair(),"audit settings")
    return Domain()


def run():
    data=Domain()
    return dict(**provenance(CODES,(CHART,FOLD)),passed=True,
                constants=packed(**data.constants),audit=data.audit(),
                scope="Infinite-chain spatial-field maximum certified on T,delta. "
                      "Uniform two-onset classification and depth/delta_offset^2 bounds "
                      "on delta_inner only. Temperatures outside the box are unclassified.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=REGION)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    r=run()
    write(args.output,r)
    for key in ("M_edge_gap_lower","g_edge_gap_lower","depth_first","depth_cont","depth_ratio"):
        print(key,list(map(float,r["audit"][key])))
