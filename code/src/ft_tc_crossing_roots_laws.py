"""Asymptotic observables at the finite-amplitude and continuous folds."""
import argparse
from pathlib import Path

from ft_tc_enclosure import quartic_box
from ft_tc_crossing_roots import HERE,box,verified,write,provenance,demand


def first(row):
    g,t,p=[box(row[k]) for k in ("g","T","P")]
    k=1/(16*g*g)
    h=box(row["eta"])
    fd=box(row["F_Delta"])
    w=box(row["width_over_sqrt"])
    q=box(row["abs_Q_over_sqrt"])
    slope=-2*k*h/(t*g*fd)
    w_g=w*slope.sqrt()
    q_g=q*slope.sqrt()
    product=8*t*p/g
    demand(p.lo>0 and slope.lo>0 and not (w_g*q_g-product).sign(),"touching slope")
    # L=log eta. Conditional depth and the between-centre offset at fixed g.
    return dict(delta_g=slope,width_g=w_g,abs_Q_g=q_g,product_g=product,
                energy_depth_delta=q*w/(4*t),energy_depth_g=2*p/g,
                centre_offset_over_width2=1/(8*t))


def second(row):
    g,t,d=[box(row[k]) for k in ("g","T","delta")]
    k=1/(16*g*g)
    a=-box(row["alpha_Delta"])
    c=-box(row["alpha_TT"])
    a4=quartic_box(t,d,"beta").v
    slope=2*k/(a*g)
    w=box(row["width_over_sqrt"])
    p=k*a/(2*a4)
    p_w2=k*c/(16*a4)
    demand(a.lo>0 and c.lo>0 and a4.lo>0 and not (p/(w*w)-p_w2).sign(),
           "continuous fold")
    return dict(a4=a4,delta_g=slope,width_g=w*slope.sqrt(),Pmax_delta=p,
                Pmax_g=p*slope,Pmax_over_width2=p_w2,energy_depth_delta2=a*a/(4*a4),
                heat_capacity_jump_delta=t*a*c/a4,heat_capacity_jump_over_Pmax=2*t*c/k,
                centre_offset_over_width2=1/(16*t))


def run():
    paths=[HERE/name for name in ("fold.json","continuous.json","interior.json")]
    a,b,c=map(verified,paths)
    demand(all(doc["passed"] for doc in (a,b,c)),"prior certificates")
    lab=lambda v:{k:x.pair() for k,x in v.items()}
    code=("crossing_roots_laws","crossing_roots","enclosure","scale_field",
          "upper_join","global_report","open_trace")
    return dict(**provenance(code,paths),passed=True,first=lab(first(a["folds"][1])),
                second=lab(second(b["folds"][1])),
                scope="Leading asymptotic coefficients at the two central folds only.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
