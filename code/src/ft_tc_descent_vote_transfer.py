"""Three known sign controls and direct medians without amplitude reweighting."""
import argparse
from pathlib import Path

from ft_tc_descent_vote import (RUN, SOURCE, KERNEL, SPECTRA, GAIN, S, I, pt, power,
                                 fmt, box, read, windows, evidence, prepare, evaluate,
                                 verified, provenance, demand, write)

THREE = ((".125",1),(".15",-1),(".195",-1))
ERROR = pt("1e-10")
GOAL = pt(".0033")
VOTES = RUN/"vote/votes.json"
CODE = (*SOURCE,"descent_vote_transfer")


def count(rate):
    """Use 0.0033 error per temperature to get a simultaneous 99% statement."""
    if rate.lo<=0:
        return None
    left,right = 0,1
    while power(1-rate,right).hi>=GOAL.lo:
        left,right = right,2*right
        demand(right<2**60,"budget overflow")
    while left+1<right:
        k = (left+right)//2
        if power(1-rate,k).hi<GOAL.lo:
            right = k
        else:
            left = k
    return dict(count=right,error=fmt(power(1-rate,right).hi))


def case(data,p0,size,rho,coarse=1):
    """rho=None for direct sign of the gated median, otherwise three-state calibration."""
    n = 10**6*size
    if rho is None:
        threshold = p0.sqrt()
        gates = ((pt(".04"),threshold),(threshold,None))
        protocol,weight = "median","1"
    else:
        gates = windows(".045",".101",".10323",p0)
        protocol,weight = "guard",rho
    rows = []
    for t,side in THREE:
        ref = data[t][0]["ref"]
        amp = box(ref["P"]).sqrt()*I(S-GAIN.hi,S+GAIN.hi)
        win = gates[int(side==1)]
        demand((box(ref["P"])-p0).sign()==side and amp.lo>win[0].hi and
               (win[1] is None or amp.hi<win[1].lo),"retained sign")
        ev = evidence(prepare(data[t],n,ERROR,coarse),gates,side)
        stats = evaluate(ev,side,weight)
        stats["budget"] = count(pt(stats["rate"]))
        rows.append(dict(T=t,side=side,evidence=ev,**stats))
    out = dict(N=n,protocol=protocol,coarse=coarse,rho=weight,states=rows)
    if all(q["budget"] for q in rows):
        out["shots"] = [q["budget"]["count"] for q in rows]
        out["union"] = fmt(sum(pt(q["budget"]["error"]).hi for q in rows))
    return out


def run():
    files = [KERNEL,SPECTRA,VOTES]
    info = provenance(CODE,files)
    data,p0 = read()
    old = verified(VOTES)
    demand(old["negative_control"]["T"]==".15" and
           old["negative_control"]["positive"]["budget"],"holdout check")
    tests = [
        (20,".65",1),(30,".65",2),(30,".65",1),(60,"1",1),
        (2000,None,1),(2500,None,1),(3000,None,2),(3000,None,1),
    ]
    results = []
    for size,rho,k in tests:
        row = case(data,p0,size,rho,k)
        print(size,rho,k,[x["budget"] and x["budget"]["count"]
                           for x in row["states"]],flush=True)
        results.append(row)
    demand(info==provenance(CODE,files),"input drift")
    return dict(**info,passed=True,threads=1,delta=".38",g_error=fmt(ERROR.lo),
                gain_error=fmt(GAIN.hi),single_error=fmt(GOAL.lo),P0=p0.pair(),
                guard=[".045",".101",".10323"],median_gate=".04",checks=results,
                scope="Three selected controls, no all-temperature transfer guarantee.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    path = p.parse_args().output
    demand(not path.exists(),"output exists")
    write(path,run())
