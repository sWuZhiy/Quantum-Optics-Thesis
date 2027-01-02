"""Certify every turn tube and the quartic sign by conditional and flip averages.

Only the proposed rectangles are read from the original sign table.
"""
import argparse
from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path

from ft_tc_enclosure import I, S, scaled, quartic_box
from ft_tc_review_cold import Box, alpha, slope, z_derivatives
from ft_tc_review_minors import PREV, provenance, require, save

UNIT = I(scaled(".8"))
PEAK = I(scaled(".4633715621969125"),scaled(".4633715621969127"))
TMIN = scaled("2.73939327688782")
TILES = PREV/"locus/sign.json"


def direct(v):
    return Box(*v.pair())


def outward(v):
    return I(Fraction(v.lo)*S//1,-(-Fraction(v.hi)*S//1))


def middle(v):
    return I((v.lo+v.hi)//2)


@lru_cache(None)
def solve(zval):
    """Enclose the unique stationary temperature with a fresh sign bisection."""
    z = direct(I(zval))
    a,b = scaled("2.73"),scaled("4.80")
    for _ in range(81):
        t = (a+b)//2
        q = slope(direct(I(t)),z)
        if q.lo>0:
            a = t
        elif q.hi<0:
            b = t
        else:
            raise ArithmeticError("undecided bisection")
    require(slope(direct(I(a)),z).lo>0>slope(direct(I(b)),z).hi,"endpoint signs")
    return I(a,b)


def tube(t,z):
    for j in (z.lo,z.hi):
        a = slope(direct(I(t.lo)),direct(I(j)))
        b = slope(direct(I(t.hi)),direct(I(j)))
        require(a.lo>0>b.hi,"stationary point escaped")
    if z.lo <= PEAK.hi and z.hi >= PEAK.lo:
        require(t.lo <= TMIN, "interior minimum")


def narrow(z):
    a,b = solve(z.lo),solve(z.hi)
    l = min(a.lo,b.lo)
    if z.lo <= PEAK.hi and z.hi >= PEAK.lo:
        l = min(l,TMIN)
    return I(l,max(a.hi,b.hi))


def enclosure(t,z):
    b,d = UNIT/t,UNIT*z
    ft = quartic_box(b,d,axis="beta").d/UNIT
    fz = quartic_box(b,d).d*UNIT
    tc,zc = middle(t),middle(z)
    value = quartic_box(UNIT/tc,zc*UNIT).v
    return value+ft*(t-tc)+fz*(z-zc),ft,fz


def certify(t,z,side,rows,depth=0):
    require(depth<12,"sign recursion")
    f,ft,fz = enclosure(t,z)
    if side and f.sign()==side:
        rows.append(dict(t=t.pair(),z=z.pair(),sign=side,F=f.pair()))
        return
    if not side:
        gt = outward(slope(direct(t),direct(z),True)[1])
        gz = outward(z_derivatives(direct(t),direct(z)).d)
        require(gt.hi<0 and ft.hi<0, "simple turn and thermal zero")
        along = fz-ft*gz/gt
        require(along.lo>0, "quartic orientation")
        rows.append(dict(t=t.pair(),z=z.pair(),sign=0,along=along.pair(),
                         F_T=(-ft*t*t/UNIT).pair()))
        return
    m = middle(z).lo
    for a in (I(z.lo,m),I(m,z.hi)):
        sub = narrow(a)
        certify(sub,a,side,rows,depth+1)


def isolate():
    ends = []
    for v,expected in ((".0448192072001922",-1),(".0448192072001924",1)):
        z = I(scaled(v))/UNIT
        require(z.lo==z.hi, "endpoint")
        t = solve(z.lo)
        f = quartic_box(UNIT/t,UNIT*z).v
        require(f.sign()==expected, "root not bracketed")
        ends.append(dict(z=z.pair(),t=t.pair(),F=f.pair()))
    z = I(scaled(ends[0]["z"][0]),scaled(ends[1]["z"][1]))
    t = narrow(z)
    a = outward(alpha(direct(t),direct(z)))
    return dict(checks=ends,delta=(UNIT*z).pair(),T=(UNIT/t).pair(),
                g=(1/(4*a.sqrt())).pair())


def run(cold):
    obj = json.loads(cold.read_bytes())
    require(obj["passed"] and obj["maximum"]["faces"][0]["t"]==
            ["2.73939327688782","2.73939327688784"] and
            obj["maximum"]["faces"][0]["z"]==PEAK.pair(),"turn maximum")
    src = Path(__file__).resolve()
    coldcode = src.with_name("ft_tc_review_cold.py")
    files = provenance(src,coldcode,src.with_name("ft_tc_enclosure.py"),cold,TILES)
    key = "code/src/ft_tc_review_cold.py"
    require(files["hashes"][key]==obj["hashes"][key],"cold implementation")
    panels = json.loads(TILES.read_bytes())["segments"]
    loc = 0
    out = []
    for i,row in enumerate(panels):
        t,z = (I(*map(scaled,row[s])) for s in ("t","z"))
        require(z.lo==loc and z.lo<z.hi and 0<t.lo<t.hi,"partition")
        tube(t,z)
        if z.hi<=scaled(".056023"):
            side = -1
        elif z.lo>=scaled(".056025"):
            side = 1
        else:
            require(z.pair()==["0.056023","0.056025"],"central cell")
            side = 0
        certify(t,z,side,out)
        loc = z.hi
        if i%100==0:
            print(i,len(out),flush=True)
    require(loc==scaled(".55") and len(panels)==691 and
            sum(r["sign"]==0 for r in out)==1 and
            all(x["z"][1]==y["z"][0] for x,y in zip(out,out[1:])), "incomplete cover")
    print("cells",len(out),flush=True)
    return dict(**files,passed=True,original=len(panels),segments=out,
                crossing=isolate(),scope="Thermodynamic zero-field quartic along the turn.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cold",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    require(not args.output.exists(),"output exists")
    save(args.output,run(args.cold.resolve()))
