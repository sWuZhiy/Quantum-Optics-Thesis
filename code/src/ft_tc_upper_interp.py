"""Reconstruct outward tensor interpolants for the upper branch, with raw-input checks."""
from functools import lru_cache
import gzip
import json
from pathlib import Path

from ft_tc_global_report import ROOT, sha
from ft_tc_enclosure import I, ONE, ZERO, S, scaled
from ft_tc_open_trace import demand
from ft_tc_rectangle import transform, derivative
import ft_tc_upper_nodes as nodes
import ft_tc_upper_core as core


def build(records,nb,nd,layout):
    """Order of a tensor is [beta][Delta][field power]."""
    cols = [transform(records[i:i+nd]) for i in range(0,len(records),nd)]
    rows = [transform([col[k] for col in cols]) for k in range(nd)]
    out = {}
    start = 0
    for label,n in layout.items():
        out[label] = [[rows[j][i][start:start+n] for j in range(nd)] for i in range(nb)]
        start += n
    return out


def read(panel, base):
    if panel=="core":
        f = base/"core.json"
        doc = json.loads(f.read_bytes())
        n = core.N
        demand(doc["hashes"]==core.sources() and (doc["N"],doc["scale"])==(64,S) and
               doc["bounds"]==list(core.BOUNDS) and len(doc["nodes"])==n*n,"quartic provenance")
        for index in (0,1003,n*n-1):
            demand(doc["nodes"][index]==core.compute(index),"quartic replay")
        rows = []
        for idx,(num,lo,hi) in enumerate(doc["nodes"]):
            demand(num==idx,"quartic order")
            rows.append([I(lo,hi)])
        return build(rows,n,n,{"a4":1}),[f]
    f = base/panel/"nodes.json"
    raw = f.with_name("nodes.jsonl.gz")
    doc = json.loads(f.read_bytes())
    nb,nd,*bounds = nodes.PANELS[panel]
    demand(doc["source"]==nodes.sources() and sha(raw)==doc["sha256"],"worker provenance")
    target = dict(grid=[nb,nd],bounds=bounds,panel=panel,degree=40,q="1.35",c=".65",J="-0.2",omega="1")
    demand(all(doc[k]==v for k,v in target.items()),"wrong grid parameters")
    layout = {"a4":1,"a":1,"W":41,"shift":41,"trace":41,"det":38}
    if panel=="arm":
        layout["ring"] = 41
    rows = []
    with gzip.open(raw,"rt",encoding="ascii") as stream:
        for i,line in enumerate(stream):
            rec = json.loads(line)
            t,d = nodes.coordinates(panel,i)
            demand(rec["index"]==i and rec["T"]==t.pair() and rec["delta"]==d.pair(),"coordinates")
            demand({k:len(v) for k,v in rec["values"].items()}==layout,"degree mismatch")
            if i in (0,nb*nd//2+17,nb*nd-1):
                demand(rec==nodes.compute((panel,i)),"worker replay")
            rows.append([I(*v) for k in layout for v in rec["values"][k]])
    demand(len(rows)==nb*nd,"incomplete grid")
    return build(rows,nb,nd,layout),[f,raw]


def axes(panel):
    t0,t1,d0,d1 = map(lambda x:I(scaled(x)),
                        core.BOUNDS if panel=="core" else nodes.PANELS[panel][2:])
    return t1.inv(),t0.inv(),d0,d1


def rescale(v,low,high):
    return (2*v-low-high)/(high-low)


def physical(panel, s, t):
    b0,b1,d0,d1 = axes(panel)
    return (2/(b0+b1+(b1-b0)*s), (d0+d1+(d1-d0)*t)/2)


def gradients(panel,arr):
    b0,b1,d0,d1 = axes(panel)
    vals = [[v[0] for v in row] for row in arr]
    db = list(zip(*(derivative(col) for col in zip(*vals))))
    dd = [derivative(row) for row in vals]
    d2 = [derivative(row) for row in dd]
    def scale(mat,fac):
        return [[x*fac for x in row] for row in mat]
    factor = 2/(d1-d0)
    return {"F":vals,"Fb":scale(db,2/(b1-b0)),"Fd":scale(dd,factor),"Fdd":scale(d2,factor*factor)}


def chebyshev(n,x):
    vals = [ONE,x]
    for _ in range(2,n):
        vals.append(2*x*vals[-1]-vals[-2])
    return vals[:n]


@lru_cache(maxsize=2048)
def weights(n,lo,hi):
    """Markov and trigonometric bounds on [-1,1], monotonicity to the right."""
    demand(-S<=lo<=hi<=scaled("1.163"),"outside interpolation range")
    if lo>=S:
        return [I(a.lo,b.hi) for a,b in zip(chebyshev(n,I(lo)),chebyshev(n,I(hi)))]
    if hi>S:
        return [I(a.lo,b.hi) for a,b in zip(weights(n,lo,S),chebyshev(n,I(hi)))]
    mid = (lo+hi)//2
    r = hi-mid
    vals = chebyshev(n,I(mid))
    diff = ONE-I(max(-lo,hi))*I(max(-lo,hi))
    slope = (I(r)/diff.sqrt()).hi if diff.lo>0 else n*r
    return [I(max(-S,v.lo-min(i*i*r,i*slope)),min(S,v.hi+min(i*i*r,i*slope)))
            for i,v in enumerate(vals)]


class Tensor:
    """Polynomial in x with bivariate Chebyshev coefficients.

    Small terms are bounded in absolute value once and put into the interval
    for the constant tensor mode at the SAME field power. Nothing is dropped.
    """
    def __init__(self,mat,extra=False):
        self.nb,self.nd = len(mat),len(mat[0])
        size = len(mat[0][0])
        self.entries = {}
        rho = [0]*size
        for i,row in enumerate(mat):
            w = (I(scaled("1.8")) if extra else ONE)
            weight = ONE
            for _ in range(i):
                weight *= w
            for j,vec in enumerate(row):
                terms = []
                for p,z in enumerate(vec):
                    mag = (z.mag()*weight.hi+S-1)//S
                    if mag <= 10**37:
                        rho[p] += mag
                    else:
                        terms.append((p,z.lo,z.hi))
                if terms:
                    self.entries[i,j] = terms
        self.error = rho

    def at(self,s,t):
        sb = weights(self.nb,s.lo,s.hi)
        td = weights(self.nd,t.lo,t.hi)
        lows = [0]*len(self.error)
        highs = lows.copy()
        for (i,j),terms in self.entries.items():
            w = sb[i]*td[j]
            a,b = w.lo,w.hi
            for p,c,d in terms:
                ends = (a*c,a*d,b*c,b*d)
                lows[p] += min(ends)
                highs[p] += max(ends)
        return [I(l//S-r,-(-u//S)+r) for l,u,r in zip(lows,highs,self.error)]
