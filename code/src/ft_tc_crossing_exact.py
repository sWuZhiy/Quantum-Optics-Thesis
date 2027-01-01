"""No other normal-phase crossings outside the low-field scaling box."""
import argparse
from pathlib import Path
import gzip
import json
from ft_tc_crossing_exact_nodes import DLO,GHI,axes,sources,BASE,N,NAMES,roots
from ft_tc_crossing_roots_warm import alias,pencils
from ft_tc_crossing_levels import positive
from ft_tc_crossing_fredholm import SOURCES
from ft_tc_crossing_atlas import I,ONE,ZERO,fmt,mid,scaled,pm
from ft_tc_rectangle import derivative,transform
from ft_tc_scale_field import dot,provenance
from ft_tc_upper_join import verified,box
from ft_tc_global_report import write
from ft_tc_crossing_roots_cold import Ring,SEAMS,TINY,SMALL,HI,B1,B2,pt,power,trace_path
from ft_tc_crossing_atlas import S,demand
from functools import lru_cache


class Cold(Ring):
    def __init__(self):
        self.d = DLO
        self.g = GHI
        self.k = 1/(16*self.g*self.g)
        demand(16*self.k.lo*self.k.lo*HI.lo>S**3 and
               pt(".04").hi<self.d.lo<pt(".05").lo,"domain")
        self.z = "tangent"
        self.left,self.right = Ring(4),Ring(5)
        self.weight = (self.d-self.left.d)/(self.right.d-self.left.d)

    @lru_cache(maxsize=None)
    def values(self,b):
        return [a*(1-self.weight)+r*self.weight for a,r in
                zip(self.left.values(b),self.right.values(b),strict=True)]

CODE = tuple(dict.fromkeys((*NAMES,*SOURCES,"crossing_roots_cold","crossing_roots_ring",
        "crossing_roots_schur","crossing_roots_warm","crossing_roots_trace",
        "crossing_atlas","crossing_levels","rectangle","upper_bounds","scaleup_field_fold",
        "upper_join","scaleup_field_witness_nodes","crossing_exact")))
LOW,HIGH = pt(".213889"),pt(".2139085")
HOT = pt(".4")
M = 1/(16*GHI*GHI)


def path(folder,i):
    return folder/str(i)/"values.json.gz"


class Panel:
    def __init__(self,folder,i):
        self.i=i
        self.b,self.r = axes(i)
        self.a,self.c = self.b.lo-self.r.lo,self.b.lo+self.r.lo
        self.budget,self.err = alias(i,DLO,M)
        node = json.loads(gzip.decompress(path(folder,i).read_bytes()))
        demand(node["hashes"]==sources() and node["base"]==BASE and node["index"]==i
               and node["centre"]==self.b.pair() and node["half"]==self.r.pair()
               and node["delta"]==DLO.pair() and node["nodes"]==N and node["degree"]==40
               and (node["J"],node["omega"],node["seed"])==("-0.2","1",None),"nodes")
        values = [pencils(v,self.b+self.r*y,M,"normal")
                  for v,y in zip(node["values"],roots(N),strict=True)]
        cols = list(zip(*transform(values)))
        self.data = []
        for col in cols:
            dv = derivative(col)
            self.data.append((col,dv,I(sum(x.mag() for x in derivative(dv)))))

    def test(self,beta,x,y):
        r = (beta-self.b)/self.r
        t = I(max(-S,r.lo),min(S,r.hi))
        c = mid(t)
        h = pm(t-c)
        h2 = I(0,(h*h/2).hi)
        v = [ONE,c]
        for _ in range(2,N):
            v.append(2*c*v[-1]-v[-2])
        vals = [dot(v,a)+dot(v,b)*h+pm(u*h2) for a,b,u in self.data]
        out = []
        for k in range(0,164,41):
            co = vals[k:k+41]
            co[0] -= I(self.err)
            try:
                out.append(positive(co,x,y,35))
            except ArithmeticError:
                return
        return out

    def cover(self,a,b,x,y,level=0):
        proof=self.test(I(a,b),x,y)
        if proof:
            return [dict(beta=I(a,b).pair(),positive=proof)]
        demand(level<28,"coverage "+str((self.i,fmt(a),fmt(b),fmt(y.hi))))
        c=(a+b)//2
        return self.cover(a,c,x,y,level+1)+self.cover(c,b,x,y,level+1)


def warm(folder):
    zones = [(pt(a),pt(b),pt(x)) for a,b,x in SEAMS]
    zones.extend(((pt(".17"),LOW,HI),(HIGH,HOT,HI)))
    parts = [[] for _ in zones]
    panels = []
    for i in range(8):
        p=Panel(folder,i)
        n=0
        for rows,(l,h,x) in zip(parts,zones):
            a,b = max(p.a,h.inv().lo),min(p.c,l.inv().hi)
            if a>=b: continue
            added=p.cover(a,b,ZERO,x)
            rows.extend(added)
            n+=len(added)
        panels.append(dict(i=i,range=I(p.a,p.c).pair(),budget=p.budget))
        print(i,n,flush=True)
    proof=[]
    for rows,(l,h,x) in zip(parts,zones):
        demand(box(rows[0]["beta"]).lo<=h.inv().lo and box(rows[-1]["beta"]).hi>=l.inv().hi
               and all(v["beta"][1]==q["beta"][0] for v,q in zip(rows,rows[1:])),
               "panel gap")
        proof.append(dict(T=I(l.lo,h.hi).pair(),xmax=x.pair(),blocks=rows))
    return dict(stages=proof,panels=panels)


def run(folder,region,fold):
    limit = verified(region)
    ref = verified(fold)
    a = limit["audit"]
    temp = box(a["T"])
    t0,d0,g0 = box(ref["T"]),box(ref["delta"]),box(ref["constants"]["g"])
    width = pt("1e-12")
    demand(limit["passed"] and ref["passed"] and temp.lo<LOW.lo<t0.lo<t0.hi<HIGH.hi<temp.hi,
           "nesting")
    demand((d0-DLO-width).lo>0 and (GHI-g0-width).lo>0 and
           (M-1/(8*HOT)).lo>0,"parameter cover")
    ctr=box(a["delta_inner"])
    demand(ctr.lo<(d0-width).lo<(d0+width).hi<ctr.hi,"inner band")
    ring=Cold().run()
    pilots=warm(folder)
    deps=[region,fold,trace_path(4),trace_path(5),*(path(folder,i) for i in range(8))]
    return dict(**provenance(CODE,deps),passed=True,cold=ring,warm=pilots,
        d_lower=DLO.pair(),g_upper=GHI.pair(),outside=[LOW.pair(),HIGH.pair()],
        half_width=width.pair(),
        scope="All x and T outside the inner temperature interval. Larger delta by ferromagnetic order.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("input","region","fold","output"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    if a.output.exists(): raise FileExistsError(a.output)
    write(a.output,run(a.input.resolve(),a.region.resolve(),a.fold.resolve()))
