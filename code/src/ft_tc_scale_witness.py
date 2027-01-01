"""Independent finite-field signs via full 6- and 7-site traces at fixed g.

The supplied coexistence boxes only select test inputs. A pointwise sign
for a nonzero field cannot exclude other fields or prove coexistence.
"""
import argparse
from collections import Counter
from math import factorial
from pathlib import Path
import platform
import subprocess

from ft_tc_bridge_rings import ORDER, decision, power
from ft_tc_bridge_thermal import box, point, cost
from ft_tc_pair_trace import trace
from ft_tc_enclosure import I, S, ZERO, fmt
from ft_tc_global_report import ROOT, sha, write
from ft_tc_open_trace import demand
from ft_tc_upper_join import verified

TARGETS = ((0, "1e-6"), (1, "1e-6"), (0, "1e-8"), (1, "1e-8"), (1, "prior"))


def periodic(n, t, d, h):
    """Forward positive Taylor sum with a shift chosen from the actual diagonal.

    The earlier bridge used n*(.2+d/2)/T; that loose upper bound on the
    spin energy can overshoot the 45-norm check on the colder side here.
    """
    size=1<<n
    def rotate(i,s):
        return ((i<<s)|(i>>(n-s)))&(size-1)
    def orbit(i):
        j=int(f"{i:0{n}b}"[::-1],2)
        return min(rotate(a,b) for a in (i,j) for b in range(n))
    classes=Counter(orbit(i) for i in range(size))
    links=[[i^(1<<s) for s in range(n)] for i in range(size)]
    diag=[]
    for i in range(size):
        zz=n-2*(i^rotate(i,1)).bit_count()
        mag=2*i.bit_count()-n
        diag.append((point(".2")*zz-d*mag/2)/t)
    shift=I(-min(y.lo for y in diag))
    shifted=[y+shift for y in diag]
    f=h/(2*t)
    demand(t.lo>0 and f.lo>=0 and 0<shift.lo<=32*S and
           min(y.lo for y in shifted)>=0 and max(y.hi for y in shifted)+n*f.hi<=45*S,
           "positive series or shift")
    demand(90<ORDER+2 and 2*S*45**(ORDER+1)<factorial(ORDER+1),"series tail")

    def endpoint(upper):
        a=[y.hi if upper else y.lo for y in shifted]
        b=f.hi if upper else f.lo
        value=0
        for i, multiplicity in classes.items():
            v=[0]*size
            total=v[i]=S
            for j in range(1,ORDER+1):
                den=S*j
                bias=den-1 if upper else 0
                v=[(x*y+b*sum(v[q] for q in link)+bias)//den
                   for x,y,link in zip(v,a,links,strict=True)]
                total+=v[i]
            value+=total*multiplicity
        return value+size if upper else value
    return I(endpoint(False), endpoint(True))*(-shift).exp()


def field_point(t,d,g,x):
    # Normalize the zero-field transfer matrix by its down-down entry first.
    b=t.inv()
    w=(-b*(d+point(".8"))/2).exp()
    v=(-b*d).exp()
    root=(1+v+((1-v)*(1-v)+4*w*w).sqrt())/2
    level=root*(b*(point(".2")+d/2+cost(g)*x)).exp()
    h=x.sqrt()
    z=[periodic(n,t,d,h)/power(level,n) for n in (6,7)]
    norm=(trace(b,d,h,h)-2*trace(b,d,h,ZERO)+trace(b,d,ZERO,ZERO))/(level*level)
    tail=power(norm,3)
    label=decision(*z,tail)
    return dict(T=fmt(t.lo), z6=z[0].pair(), z7=z[1].pair(), tail=tail.pair(), witness=label)


def setup(row):
    tc, ts, gap, g, x = (box(row[k]) for k in ("Tc", "Ts", "gap", "g", "x"))
    demand(g.lo == g.hi > 0 and x.lo > 0 and tc.lo < tc.hi < ts.lo,
           "invalid coexistence coordinates")
    demand(gap.lo > 0 and (ts-tc).pair() == gap.pair(), "gap mismatch")
    return tc, ts, gap, g, I((x.lo+x.hi)//2)


def check_pair(row, d):
    tc, ts, gap, g, x = setup(row)
    # First try the actual ends of the certified Tc interval. Never go above Ts.
    for factor in ("0", "1e-8", "1e-5", ".01"):
        expansion = (point(factor)*I(gap.lo)).lo
        probes = (I(tc.lo-expansion), I(tc.hi+expansion))
        demand(0 < probes[0].lo < probes[1].hi < ts.lo, "outside heating interval")
        try:
            data = [field_point(t, d, g, x) for t in probes]
        except ArithmeticError as exc:
            if str(exc) != "unresolved trace comparison":
                raise
            continue
        demand([z["witness"] for z in data]==["NP","SR"], "opposite sign")
        for z in data:
            z["D_sign"] = 1 if z["witness"] == "NP" else -1
        return dict(end=row["end"], tag=row["tag"], g=fmt(g.lo), x=fmt(x.lo),
                    Tc=tc.pair(), Ts=ts.pair(), expansion=fmt(expansion),
                    expansion_over_gap=(I(expansion)/gap).pair(), probes=data)
    raise ArithmeticError("insufficient precision at all probe offsets")


def audit(doc, scaling):
    demand(doc["delta"] == scaling["delta"] and doc["order"] == ORDER, "setup")
    for sample, (end, tag) in zip(doc["rows"], TARGETS, strict=True):
        ref, = (a for a in scaling["rows"] if (a["end"], a["tag"]) == (end, tag))
        tc, ts, gap, g, x = setup(ref)
        demand((sample["end"], sample["tag"]) == (end, tag)
               and (sample["Tc"], sample["Ts"]) == (tc.pair(), ts.pair())
               and sample["g"] == fmt(g.lo) and sample["x"] == fmt(x.lo), "input drift")
        width = point(sample["expansion"])
        demand(0 <= width.lo and 100*width.hi <= gap.lo and
               (width/gap).pair() == sample["expansion_over_gap"], "oversized offset")
        for z, t, sign in zip(sample["probes"], [tc.lo-width.lo,tc.hi+width.lo],
                              [1,-1], strict=True):
            demand(t<ts.lo and z["T"]==fmt(t) and z["D_sign"]==sign, "probe drift")
            label = decision(*(box(z[k]) for k in ("z6","z7","tail")))
            demand(z["witness"] == label == ("NP" if sign==1 else "SR"), "trace mismatch")


def run(path):
    scale = verified(path)
    demand(scale["passed"] and point(scale["delta"]).lo == point(".40024").lo,
           "scaling inputs")
    files = [path]+[Path(__file__).resolve().with_name("ft_tc_"+k+".py") for k in
                     ("scale_witness","bridge_rings","bridge_thermal","enclosure",
                      "pair_trace","global_report","upper_join","open_trace")]
    def hashes():
        return {p.relative_to(ROOT).as_posix():sha(p) for p in files}
    before = hashes()
    rows = []
    for end,tag in TARGETS:
        row, = (r for r in scale["rows"] if (r["end"],r["tag"])==(end,tag))
        rows.append(check_pair(row,point(scale["delta"])))
        print(end,tag,rows[-1]["expansion_over_gap"],flush=True)
    demand(before==hashes(), "source drift")
    doc = dict(seed=None,base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,
               text=True).strip(),J="-0.2",omega="1",python=platform.python_version(),
               order=ORDER, delta=scale["delta"], hashes=before, passed=True, rows=rows,
               scope="NP/SR mean positive/negative D_g at the specified fixed x only. "
                     "Complete periodic traces and a common two-site tail bound. "
                     "No independent global search or proof of uniqueness.")
    audit(doc,scale)
    return doc


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True,help="scaling.json")
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
