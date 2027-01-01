"""Outward enclosure of the tricritical point on a thermal turning line.

Units J=-1/5, h=4 g phi, omega=hbar=k_B=1.  All sign decisions in
this module use integer endpoints including for the contraction proof.
"""
import argparse
from pathlib import Path

from ft_tc_enclosure import I, S, ONE, ZERO, Jet, fmt, scaled, quartic_box
from ft_tc_global import certify
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_sextic_box import sextic_box


SOURCES=("scaleup_field_fold","sextic_box","enclosure","global","open_trace",
         "scale_field","global_report")


def pt(s):
    return I(scaled(s))


def alpha(t,d,vt=1,vd=0):
    """-a2, 1st and 2nd derivatives along (T,Delta)+u(vt,vd)."""
    demand(t.lo>0 and (d.lo>0 or d.lo==d.hi==vd==0) and d.hi<scaled(".8"),"response domain")
    b=Jet(t,vt*ONE).inv()
    z=Jet(d,vd*ONE)
    hi=z+pt(".8")
    lo=pt(".8")-z
    w=(-b*hi/2).exp()
    v=(-b*z).exp()
    u=2*w/(1-v+((1-v)*(1-v)+4*w*w).sqrt())
    def kernel(e):
        return (1-(-b*e).exp())/e
    k=b if not d.hi else kernel(z)
    val=kernel(hi)+2*u*w*k+u*u*v*v*kernel(lo)
    return val/(4*(1+w*u)*(1+w*u)*(1+u*u))


def equations(t,d):
    f=quartic_box(t,d,"beta")
    fd=quartic_box(t,d,"delta")
    a=alpha(t,d)
    mixed=(alpha(t,d,1,1).dd-alpha(t,d,0,1).dd-a.dd)/2
    return [f.v,a.d], [[-f.d/(t*t),fd.d],[a.dd,mixed]]


def mid(u):
    return I((u.lo+u.hi)//2)


def determinant(j):
    (a,b),(c,d)=j
    return a*d-b*c


def hull_intersect(u,v):
    return I(max(u.lo,v.lo),min(u.hi,v.hi))


def krawczyk(cell):
    x=list(map(mid,cell))
    f,j0=equations(*x)
    _,j=equations(*cell)
    (a,b),(c,d)=j0
    det=determinant(j0)
    inv=[[mid(v/det) for v in row] for row in ((d,-b),(-c,a))]
    demand(determinant(inv).sign()!=0,"singular preconditioner")
    new=[]
    lipschitz=0
    for r in range(2):
        residual=x[r]-sum(inv[r][l]*f[l] for l in range(2))
        row=[(ONE if r==i else ZERO)-sum(inv[r][l]*j[l][i] for l in range(2))
             for i in range(2)]
        image=residual+sum(row[i]*(cell[i]-x[i]) for i in range(2))
        new.append(image)
        lipschitz=max(lipschitz,sum(z.mag() for z in row))
    demand(lipschitz<S and all(y.lo>z.lo and y.hi<z.hi for y,z in zip(new,cell)),
           "failed contraction")
    audit=dict(input=[z.pair() for z in cell],C=[[fmt(y.lo) for y in a] for a in inv],
               q=fmt(lipschitz),image=[z.pair() for z in new])
    return new,audit


def isolate():
    center=[pt(".2138987650006987"),pt(".0448192072001923")]
    box=[u+I(-10**48,10**48) for u in center]
    logs=[]
    for _ in range(3):
        box,log=krawczyk(box)
        logs.append(log)
    demand(max(z.hi-z.lo for z in box)<10**17,"large enclosure")
    return box,logs


def coefficients(t,d):
    val,j=equations(t,d)
    (ft,fd),(att,atd)=j
    demand(all(z.sign()==0 for z in val),"root")
    loc=sextic_box(t,d)
    z=alpha(t,d)
    a=hull_intersect(-loc["a2"],z.v)
    c=loc["a6"]
    demand(a.lo>0 and ft.lo>0 and c.lo>0 and not loc["a4"].sign(),"order")
    g=1/(4*a.sqrt())
    tprime=-fd/ft
    source=atd+att*tprime
    b=ft/(2*c)
    bs=-att-ft*b
    bn=-att
    demand(source.lo>0 and bs.lo>0 and bn.lo>bs.hi,"signs")
    minus=(4*a/(g*bs)).sqrt()
    plus=(4*a/(g*bn)).sqrt()
    return dict(alpha=a,a6=c,g=g,F_T=ft,F_D=fd,alpha_TT=att,alpha_TD=atd,
                det=determinant(j),Ttc_D=tprime,A_D=source,b=b,B_first=bs,B_cont=bn,
                P_over_du=a*b,Q_over_du2=t*b*bs,Q_over_P2=t*bs/(a*a*b),
                Tfold_D_first=tprime+source/bs,Tfold_D_cont=tprime+source/bn,
                depth_first=g*source*source/(4*a*bs),depth_cont=g*source*source/(4*a*bn),
                depth_ratio=bn/bs,width_first=minus,width_cont=plus,width=minus+plus,
                P_entry_over_sqrt_dg=a*b*minus,Q_entry_over_dg=4*t*a*b/g)


def run():
    (t,d),logs=isolate()
    coeff=coefficients(t,d)
    proof=certify(t,d,"root")
    return dict(**provenance(SOURCES,[]),passed=True,T=t.pair(),delta=d.pair(),
                constants={k:v.pair() for k,v in coeff.items()},
                contraction=logs,global_at_root=proof,
                scope="Locally unique intersection. Global normal-state onset at the root. "
                      "The expansions hold in an unspecified open neighborhood.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data=run()
    for key in ("T","delta"):
        print(key,data[key])
    for k,v in data["constants"].items():
        print(k,float(v[0]),float(v[1]))
    write(args.output,data)
