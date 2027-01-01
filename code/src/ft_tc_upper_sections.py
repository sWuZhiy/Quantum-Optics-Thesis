"""Isolate the old seven upper-branch sections and both window edges.

Direct quartic derivatives, independent of the bivariate interpolation.
Only an enclosing sign change and local data are asserted by this script.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from ft_tc_enclosure import I, S, scaled, quartic_box
from ft_tc_global_report import ROOT, OLD, write, sha
from ft_tc_open_trace import demand
from ft_tc_sextic_box import sextic_box

CSV = ROOT/"results/runs/2026-12-18-ft-tc-bracket-summary/summary.csv"


def isolate(delta,guess,previous):
    d = I(scaled(delta))
    center = I(scaled(guess))
    for step in range(8):
        f = quartic_box(center,d,"beta")
        slope = -f.d/(center*center)
        demand(slope.lo>0,"unexpected thermal slope")
        z = center-f.v/slope
        mid = (z.lo+z.hi)//2
        demand(scaled(".185")<mid<scaled(".26"),"proposal outside temperature window")
        if abs(mid-center.lo)<scaled("1e-27"):
            break
        center = I(mid)
    # Newton is only a proposal. The two strict signs certify existence.
    tol = scaled("1e-24")
    t = I(mid-tol,mid+tol)
    left,right = [quartic_box(I(v),d,"beta").v for v in (t.lo,t.hi)]
    demand(left.hi<0<right.lo,"unresolved root")
    qb,qd = (quartic_box(t,d,k) for k in ("beta","delta"))
    q = sextic_box(t,d)
    demand(not q["a4"].sign() and q["a6"].lo>0 and q["a2"].hi<0,"local signs")
    thermal = -qb.d/(t*t)
    demand(thermal.lo>0 and qd.d.sign()!=0,"tangent signs")
    old = None
    if previous:
        old = I(*map(scaled,previous))
        demand(old.lo<t.lo<t.hi<old.hi,"missed previous bracket")
    return dict(delta=delta,T=t.pair(),g=(1/(4*(-q["a2"]).sqrt())).pair(),
                a6=q["a6"].pair(),signs=[left.pair(),right.pair()],F_T=thermal.pair(),
                F_delta=qd.d.pair(),curve_slope=(-qd.d/thermal).pair(),
                historical=old.pair() if old else None)


def evaluate():
    with CSV.open(encoding="utf-8-sig",newline="") as f:
        old = list(csv.DictReader(f))
    rows = [isolate(".12",".24625",None)]
    for r in old:
        rows.append(isolate(r["Delta"],r["T_upper_zero_field"],
                            [r["T_low_first_order"],r["T_high_continuous"]]))
    demand([scaled(r["delta"]) for r in rows]==[i*S//100 for i in (12,15,20,25,30,35,38,39)],
           "unexpected comparison list")
    cert = OLD/"certificate.json"
    data = json.loads(cert.read_bytes())
    for r in data["verticals"]:
        d = r["delta"]
        if scaled(d)==scaled(".213"):
            rows.insert(3,isolate(d,r["roots"][0]["bracket"][0],None))
        actual, = (v for v in rows if scaled(v["delta"])==scaled(d))
        lo,hi = map(scaled,r["roots"][0]["bracket"])
        a,b = map(scaled,actual["T"])
        demand(lo<a<b<hi,"root outside earlier certificate")
    peak = I(*map(scaled,data["folds"]["peak"]["delta"]))
    for r in rows:
        relative = I(scaled(r["delta"]))-peak
        demand(relative.sign()!=0 and I(*map(scaled,r["F_delta"])).sign()==relative.sign(),
               "wrong side of fold")
    files = [Path(__file__).with_name("ft_tc_"+k+".py") for k in
             ("upper_sections","global_report","enclosure","sextic_box","open_trace")]+[cert]
    return dict(seed=None,J="-0.2",omega="1",base=subprocess.check_output(
                ["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                hashes={p.relative_to(ROOT).as_posix():sha(p) for p in files},
                csv=CSV.relative_to(ROOT).as_posix(),
                csv_lf=hashlib.sha256(CSV.read_bytes().replace(b"\r\n",b"\n")).hexdigest(),rows=rows)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",required=True,type=Path)
    out = cli.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    result = evaluate()
    for r in result["rows"]:
        print(r["delta"],r["T"][0][:18],r["g"][0][:18],r["curve_slope"][0][:14])
    write(out,result)
