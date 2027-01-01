"""Asymptotic three-temperature classification with arbitrary q decisions."""
import argparse
from pathlib import Path
from ft_tc_crossing_roots_fold import (BASE, Fold, load, make_tables, CODES,
        box, provenance, verified, write, pt, demand, I)
from ft_tc_crossing_roots_gauge import PI


def mills(x):
    demand(x.lo > 0, "positive normal threshold")
    return (-x*x/2).exp()/(x*(2*PI).sqrt())


def run():
    paths = [BASE/"fold.json", BASE/"detect"/"optical-limits.json"]
    fold, data = map(verified,paths)
    demand(fold["passed"] and data["passed"], "previous certificates")
    row = fold["folds"][1]
    g,t,x,b,z = [box(row[k]) for k in ("g","T","x","beta","z")]
    foo = Fold(make_tables(),load(BASE/"nodes.json.gz"),g)
    xx, xb = foo.evaluate(b,z,x)[3:5]
    drift = -xb/(2*x.sqrt()*t*t*xx)
    sigma_cap = (t/box(data["K1"])+8*b*g*g/12).sqrt()
    r, a = (box(data[k]) for k in ("quantum_odds","rates"))
    low, high = 146,150
    ymax = (low*I(a.hi)).exp()
    q0 = 1/(1+ymax*I(r.hi))
    qo = 1/(1+I(r.hi))
    demand(q0.lo > pt(".05").hi and q0.hi < pt(".06").lo
           and qo.lo > pt(".49").hi, "normal overlap")
    ymin = (high*I(a.lo)).exp()
    wc = ymin*I(r.lo)/(1+ymin*I(r.lo))
    wo = I(r.hi)/(ymin+I(r.hi))
    threshold = pt("112.71")
    miss = 2*mills(threshold/sigma_cap)
    wrong = mills((drift*pt("75").sqrt()-threshold)/sigma_cap)
    bound = wc*(1-miss)*(1-wo*wrong)*(1-wo*wrong)
    demand(miss.hi < pt(".1").lo and wrong.hi < pt(".1").lo
           and bound.lo > pt(".95").hi, "inner band")
    code = (*CODES, "crossing_roots_gauge", "crossing_roots_resources_band")
    return dict(**provenance(code,paths),passed=True,
                H_outer_derivative=(-drift).pair(), field_sd_cap=sigma_cap.pair(),
                normal_min_inner=q0.pair(), normal_min_outer=qo.pair(),
                threshold=threshold.pair(), center_mass_floor=wc.pair(),
                outer_mass_cap=wo.pair(), center_miss_cap=miss.pair(),
                outer_miss_cap=wrong.pair(), joint_lower=bound.pair(),
                optical_NW2=[low,high],
                scope="Limiting optimal three-temperature q decision, not a finite-W bound.")


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
