"""Low temperature jump at fixed g. All inputs are real and rounded outward."""
import argparse
from pathlib import Path
import subprocess

from ft_tc_enclosure import I,S,fmt,scaled,ZERO
from ft_tc_open_trace import demand
from ft_tc_bridge_thermal import point,box,response,cost,COLD
from ft_tc_global import ingredients,exponential
from ft_tc_pair_trace import trace
from ft_tc_global_report import ROOT, sha, write
from ft_tc_upper_join import verified
from ft_tc_bridge_join import record

X=point(".00012")
D=point(".40024")
G=point(".54773")
DS=box([".40024",".400241"])
TS=box([".1196",".13"])


def pencils(t,d,g,degree=40):
    """Enclose a fixed-cost Schur complement from BOTH sides, q=2, theta=1.8 x."""
    row=ingredients(t,d,degree)
    x=row["x"]
    L=exponential(cost(g)/t,degree)
    theta=x*point("1.8")
    w=L-theta
    u=I(0,X.hi)
    v=row["xv"].interval(u,1)
    demand(row["xv"].t[0].mag()==0 and v.hi<4*S,"D-block bound")
    demand((L-2*x).interval(u).lo>0,"resolvent failed")
    def matrix(sign):
        def entry(i,j):
            a,b,e,f=[m[i][j] for m in row["m"]]
            c=w*w*((L if i==j else 0)-a)-(L-2*theta)*b-e
            return (L+sign*2*x)*c-(f-2*theta*e+theta*theta*b)
        aa,ab,bb=entry(0,0),entry(0,1),entry(1,1)
        det=(aa*bb-ab*ab).exact_zeros(1)
        demand((aa+bb).interval(u).lo>0, "trace")
        return det
    return matrix(-1),matrix(1),v


def monotonicity():
    """Cauchy bound on the temperature derivative of the entire x^2 tail of R."""
    beta=TS.inv()
    rb=point(".6")
    b=point("7")
    h=point(".22")
    h0=point(".29")
    demand((beta-rb).lo>b.hi and (beta+rb).hi<9*S and
           (beta-rb).lo*DS.lo>scaled("2.8")*S and 9*h.hi<7*h0.lo,"complex domain")
    # Relative to the all-down weight. Delta is real throughout.
    d=point(".4")
    w=(-b*point(".6")).exp()
    v=(-b*d).exp()
    demand((v+w).hi<scaled(".08"),"constant block")
    norm=(b*(d+point(".4"))).exp()
    real0=trace(b,d,ZERO,ZERO)
    real1=trace(b,d,h0,ZERO)
    real2=trace(b,d,h0,h0)
    off=(real1-real0)/norm
    diag=((real2-2*real1+real0)/norm).sqrt()
    margin=point(".32")*(point(".6")-diag)-off
    demand(diag.hi<scaled(".6") and margin.lo>0,"Schur contour")
    # |log(lambda / lambda_0)| <= -log((1-.4)(1-.08)) < .6.
    M=point(".6")
    demand((M.exp()*point(".6")*point(".92")).lo>S,"log bound")
    ratio=X/(h*h)
    tail=M*(1+beta/rb)*ratio*ratio/(h*h-X)
    widths=verified(COLD/"summary.json")
    rect=record(COLD/"rectangle.json")
    tiles=rect["topology"]["tiles"]
    demand([t["kind"] for t in tiles[:2]]==["falling","convex"] and
           all(t["kind"]=="rising" for t in tiles[2:]) and
           box(tiles[1]["partial"]).lo>0, "cold convexity")
    # Convex middle strip: derivative lies between the two adjacent endpoint values.
    fb=I(max(box(r["partial"]).mag() for r in tiles if r["kind"]!="convex"))
    fd=I(max(box(r["F_delta"]).hi for r in tiles))
    deficit=fd*(box(widths["folds"]["touch"]["delta"])-I(DS.lo))
    demand(deficit.lo>0,"fold orientation")
    # On x >= X, H*x dominates the possible negative quartic coefficient.
    margins=[]
    for row in rect["coverage"]:
        for cell in row["fields"]:
            if "schur" in cell:
                u=I(max(X.lo,scaled(cell["x"][0])))
                margins.append((u*point(cell["schur"]["det"])-16*beta*deficit).lo)
    demand(min(margins)>0, "field confinement")
    # All 128 adjacent intervals cover the same Delta band.
    knots=[TS.lo+i*(TS.hi-TS.lo)//128 for i in range(129)]
    slopes=[response(I(a,b),DS).d.lo for a,b in zip(knots,knots[1:])]
    loss=fb*beta*beta*X+tail
    lower=I(min(slopes))-loss
    demand(lower.lo>0,"temperature derivative")
    return dict(T=TS.pair(),delta=DS.pair(),x_max=fmt(X.lo),off_squared=off.pair(),
                diag=diag.pair(),margin=margin.pair(),quartic_deficit=fmt(deficit.hi),
                confinement_slack=fmt(min(margins)),F_beta_abs=fmt(fb.hi),
                alpha_T_lower=[fmt(k) for k in slopes],tail_upper=fmt(tail.hi),
                R_T_lower=fmt(lower.lo),R_T_upper=fmt(max(response(I(a,b),DS).d.hi
                for a,b in zip(knots,knots[1:]))+loss.hi))


def exclude(det,u):
    """Cover a closed interval using convex quadratic lower envelopes of det/x."""
    a,b=det.t[1:3]
    demand(a.lo>0 and b.hi<0,"leading signs")
    def visit(l,r,depth):
        c=det.interval(I(l,r),3)
        demand(c.lo>0,"quadratic")
        # Minimize the pointwise lower polynomial with scalar lower coefficients.
        p,q,k=map(I,(a.lo,b.lo,c.lo))
        y=-q/(2*k)
        if y.hi<l:
            y=I(l)
        elif y.lo>r:
            y=I(r)
        z=p+y*(q+y*k)
        if z.lo>0:
            return [dict(x=I(l,r).pair(),lower=fmt(z.lo))]
        demand(depth<30,"unresolved exclusion "+str((fmt(l),fmt(r))))
        m=(l+r)//2
        return visit(l,m,depth+1)+visit(m,r,depth+1)
    return visit(u.lo,u.hi,0)


def bracket(mono,switch):
    """At T_high, every field outside the jump box is still above normal."""
    from ft_tc_rectangle import contiguous
    a=point(".129667434688025")
    b=point(".129667434688076")
    trial=point(".00001450275")
    jump=box([".00001438",".00001463"])
    spin=box(switch["example_spinodal"]["T"])
    demand(TS.lo<a.lo<b.lo<spin.lo<spin.hi<TS.hi and
           0<jump.lo<trial.lo<jump.hi<X.lo and (response(b,D).v-cost(G)).hi<0,
           "placement")
    left,_,v0=pencils(a,D,G)
    right,upper,v1=pencils(b,D,G)
    witness=upper.interval(trial,1)
    demand(witness.hi<0,"missing SR witness")
    covers=[]
    for det,span in [(left,I(0,X.hi)),(right,I(0,jump.lo)),(right,I(jump.hi,X.hi))]:
        cells=exclude(det,span)
        contiguous(cells,"x",span.lo,span.hi)
        covers.append(cells)
    phi=jump.sqrt()/(4*G)
    tc=I(a.lo,b.hi)
    ds=jump*box([mono["R_T_lower"],mono["R_T_upper"]])
    return dict(T=tc.pair(),spinodal_minus_T=(spin-tc).pair(),x_trial=fmt(trial.lo),
                upper_det_over_x=witness.pair(),norm_squared=[v0.pair(),v1.pair()],
                covers=covers,jump_x=jump.pair(),jump_phi=phi.pair(),
                entropy_per_spin=ds.pair(),latent_heat_per_spin=(tc*ds).pair())


def run(folder):
    report=verified(folder/"thermal.json")
    joined=verified(folder/"joined.json")
    demand(report["passed"] and joined["passed"] and report["switch"]["delta"]==[".40024",".400241"]
           and report["switch"]["g"]==[".54773",".54777"],"inconsistent thermal chart")
    mono=monotonicity()
    jump=bracket(mono,report["switch"])
    paths=[folder/"thermal.json",folder/"joined.json",COLD/"rectangle.json",COLD/"summary.json"]
    paths += [Path(__file__).resolve().with_name("ft_tc_"+k+".py") for k in
              ("bridge_jump","bridge_thermal","bridge_join","global","open_trace",
               "enclosure","pair_trace","sextic_box","rectangle","upper_join","global_report")]
    return dict(seed=None,base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,
                text=True).strip(),J="-0.2",omega="1",passed=True,
                hashes={p.relative_to(ROOT).as_posix():sha(p) for p in paths},
                monotonic=mono,example=dict(delta=fmt(D.lo),g=fmt(G.lo),**jump))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    doc=run(args.input.resolve())
    print(doc["monotonic"]["R_T_lower"])
    print({k:v for k,v in doc["example"].items() if k not in ("covers","norm_squared")})
    write(args.output,doc)
