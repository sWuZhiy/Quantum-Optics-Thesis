"""Uniform Chebyshev and field coverage at fixed longitudinal field."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, isqrt

from ft_tc_enclosure import I, ONE, S, ZERO, fmt, scaled
from ft_tc_global import P
from ft_tc_open_trace import demand
from ft_tc_rectangle import derivative, cheb_range, contiguous
from ft_tc_rectangle_nodes import roots
from ft_tc_scale_field import box, dot, point, power
from ft_tc_strong_window_bounds import limits
from ft_tc_strong_window_nodes import (DELTA, DEPTH, LABELS, PANELS, MODULES, settings,
                                       encode, provenance)
from ft_tc_strong_window_more import EXTENDED, SOURCES
from ft_tc_upper_join import verified

ALL = {**PANELS,**EXTENDED}


def transform(rows):
    """Bound the complete interpolant, then restrict the function values.

    An interval recurrence for T_255 near an endpoint is unstable. Here each
    point recurrence is rounded once per step. An error in step j propagates
    through U_(k-j), whose absolute value on [-1,1] is at most k-j+1.
    """
    n = len(rows)
    nodes = roots(n)
    x = [(v.lo+v.hi)//2 for v in nodes]
    dx = max((v-I(u)).mag() for v,u in zip(nodes,x))
    demand(all(abs(v)<=S for v in x),"node center")
    cols,radii,mags = [],[],[]
    for values in zip(*rows):
        u = [(v.lo+v.hi)//2 for v in values]
        cols.append(u)
        mags.append(sum(map(abs,u)))
        # At any real argument the vector of cardinal weights has norm <= sqrt(2).
        r2 = 2*sum((v.hi-a)**2 for v,a in zip(values,u))
        radii.append(isqrt(r2)+int(isqrt(r2)**2<r2))
    a,b = [S]*n,x
    d = n*S
    out = []
    for k in range(n):
        err = k*k*dx+k*(k-1)//2
        row = []
        factor = 2 if k else 1
        for col,m,r in zip(cols,mags,radii):
            val = factor*sum(v*t for v,t in zip(a,col))
            loss = factor*err*m+(r*d if not k else 0)
            row.append(I((val-loss)//d,-(-(val+loss)//d)))
        out.append(row)
        a,b = b,[2*t*y//S-u for t,y,u in zip(x,b,a)]
    return out


def compress(line):
    """Keep the first 64 modes. The rest contribute only to the radius."""
    demand(len(line)>=64,"short interpolation")
    radius = sum(v.mag() for v in line[64:])
    return [line[0]+I(-radius,radius),*line[1:64]]


def shifted(polys,y):
    """Translate the field polynomial by y before taking any beta ranges."""
    n = len(polys)
    factors = [power(y,j) for j in range(n)]
    result = []
    for j in range(n):
        vals = [comb(i,j)*factors[i-j] for i in range(j,n)]
        result.append([dot(v,vals) for v in zip(*polys[j:])])
    return result


def jet(poly,order=6):
    """Chebyshev coefficients for the polynomial derivatives divided by j!."""
    rows = [poly]
    for j in range(1,order+1):
        rows.append([v/j for v in derivative(rows[-1])])
    return rows[:-1],I(sum(v.mag() for v in rows[-1]))


def local_range(series,center,r):
    """Taylor bound on the truncated polynomial with a constant uncertainty."""
    rows,rem = series
    for v in rows[:0:-1]:
        rem = I(dot(v,center).mag())+r*rem
    err = (r*rem).hi
    return dot(rows[0],center)+I(-err,err)


@lru_cache(maxsize=2000)
def weights(l,r):
    out = cheb_range(I(l,r))
    demand(len(out)==64,"Chebyshev range")
    return out


def load(folder,name,replay=False):
    spec = ALL[name]
    data = verified(folder/f"window-{name}.json")
    hashes = provenance(SOURCES if name in EXTENDED else MODULES)["hashes"]
    demand((data["spec"],data["scale"],data["depth"],data["hashes"],data["labels"])==
           (spec._asdict(),S,DEPTH,hashes,list(LABELS)),"wrong node set")
    if replay:
        for i in (0,spec.n-1):
            demand(data["rows"][i]==encode(spec,i),"endpoint replay")
    d = spec.degree
    sizes = [d+1,d+1,d+1,d if spec.mode=="shift" else d-1,d+1,1,1]
    rows = [[I(*p) for p in row] for row in data["rows"]]
    demand(len(rows)==spec.n and all(len(r)==sum(sizes) for r in rows),"row sizes")
    cols = list(zip(*transform(rows)))
    start,out = 0,{}
    for label,k in zip(LABELS,sizes,strict=True):
        out[label] = cols[start:start+k]
        start += k
    cut = settings(spec.label)[0]
    if spec.mode=="shift":
        out["det"] = shifted(out["det"],cut)
    if spec.mode=="root":
        out["H"] = out["det"][1:]
    _,radius = spec.geometry()
    for label in ("z","f"):
        # Node errors placed into the constant mode above only enclose values.
        # The derivative of their degree-(n-1) polynomial obeys Markov's bound.
        key = -2 if label=="z" else -1
        r2 = 2*sum(((row[key].hi-row[key].lo+1)//2)**2 for row in rows)
        err = (spec.n-1)**2*(isqrt(r2)+1)
        diff = derivative(out[label][0])
        diff[0] += I(-err,err)
        out[label+"b"] = [[v/radius for v in diff]]
    return {k:[compress(col) for col in p] for k,p in out.items()}


def field_cells(spec,poly,err,cut):
    """Either a periodic trace or Schur positivity throughout each cell."""
    xmax,stop = scaled(spec.schur),scaled(spec.end)
    origin = cut.lo if spec.mode=="shift" else 0
    def solve(l,r,depth,conditional):
        x = I(l,r)
        if l>0:
            ring = poly["ring"].interval(x).lo-err
            if ring>0:
                return [dict(x=x.pair(),ring=fmt(ring))]
        if r<=xmax:
            det = "H" if conditional else "det"
            b = {k:poly[k].interval(x-I(origin) if k==det else x).lo-err
                 for k in ("W","shift","trace",det)}
            if min(b.values())>0:
                return [dict(x=x.pair(),schur={k:fmt(v) for k,v in b.items()})]
        if depth>=14:
            return None
        m = (l+r)//2
        left = solve(l,m,depth+1,conditional)
        if not left:
            return None
        right = solve(m,r,depth+1,conditional)
        return left+right if right else None
    cells = []
    seams = ([0,cut.lo] if spec.mode=="root" else [origin])+[xmax,stop]
    for l,r in zip(seams,seams[1:]):
        out = solve(l,r,0,spec.mode=="root" and l==0)
        if not out:
            return None
        cells.extend(out)
    return cells


def cover(spec,mat,proof):
    err = {k:scaled(v) for k,v in proof["errors"].items()}
    mid,radius = spec.geometry()
    cut,_,off = settings(spec.label)
    local = {k:[jet(v) for v in mat[k]] for k in LABELS[:-2]} if spec.mode=="shift" else {}
    def visit(l,r,depth):
        demand(depth<18,"field or sign unresolved "+str(I(l,r).pair()))
        def split():
            m = (l+r)//2
            return visit(l,m,depth+1)+visit(m,r,depth+1)
        s = I(l,r)
        beta = mid+radius*s
        w = weights(l,r)
        def value(name,code):
            return dot(mat[name][0],w)+I(-err[code],err[code])
        z,f = value("z","z0"),value("f","f0")
        k = point("3") if spec.mode=="hot" else beta
        # For the shifted comparison it is enough to use z alone in the tail.
        margin = 16*z*z*point(spec.end)-k*k
        checks = dict(tail=margin,z=z)
        if spec.mode=="shift":
            checks["negative"] = -f-off*beta
        elif spec.mode=="root":
            checks["increasing_T"] = f-beta*value("fb","f1")
        else:
            checks["positive"] = f
        if spec.mode=="hot":
            checks["alpha_beta"] = (z+beta*value("zb","z1"))/9
        if min(u.lo for u in checks.values())<=0:
            return split()
        if local:
            m = (l+r)//2
            center,half = weights(m,m),I(r-m)
            polys = {k:P([local_range(v,center,half) for v in col]) for k,col in local.items()}
        else:
            polys = {k:P([dot(z,w) for z in mat[k]]) for k in (*LABELS[:-2],"H") if k in mat}
        cells = field_cells(spec,polys,err["field"],cut)
        if not cells:
            return split()
        return [dict(s=s.pair(),f=f.pair(),checks={k:fmt(v.lo) for k,v in checks.items()},
                     cells=cells)]
    return visit(-S,S,0)


def audit(spec,rows):
    contiguous(rows,"s",-S,S)
    cut = settings(spec.label)[0].lo
    count = 0
    lows = {}
    expected = dict(shift={"negative"},root={"increasing_T"},hot={"positive","alpha_beta"},
                    warm={"positive"})[spec.mode]|{"tail","z"}
    for row in rows:
        demand(set(row["checks"])==expected and
               all(scaled(v)>0 for v in row["checks"].values()),"scalar sign")
        cells = row["cells"]
        contiguous(cells,"x",cut if spec.mode=="shift" else 0,scaled(spec.end))
        count += len(cells)
        for cell in cells:
            x = box(cell["x"])
            demand(("ring" in cell)!=("schur" in cell),"ambiguous proof")
            if "ring" in cell:
                demand(x.lo>0 and scaled(cell["ring"])>0,"periodic trace")
                entries = {"ring":cell["ring"]}
            else:
                entries = cell["schur"]
                key = "H" if spec.mode=="root" and x.hi<=cut else "det"
                demand(x.hi<=scaled(spec.schur) and set(entries)=={"W","shift","trace",key}
                       and all(scaled(v)>0 for v in entries.values()),"Schur positivity")
            for k,v in entries.items():
                lows[k] = min(lows.get(k,scaled(v)),scaled(v))
    if spec.mode=="root":
        demand("H" in lows,"zero-field conditional proof")
    return dict(bands=len(rows),cells=count,minima={k:fmt(v) for k,v in lows.items()})


def panel(folder,name,replay=False):
    spec = ALL[name]
    proof = limits(spec)
    rows = cover(spec,load(folder,name,replay),proof)
    summary = audit(spec,rows)
    return dict(name=name,spec=spec._asdict(),ellipse=proof,summary=summary,coverage=rows)
