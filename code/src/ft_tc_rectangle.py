"""Certify the entire T,Delta rectangle, from outward node polynomials.

See finite-t-rectangle.md for the complex-domain and interpolation bounds.
Only the a4>=0 subset uses the Schur exclusion. Negative a4 is handled by
the onset theorem; small-field coexistence is evaluated independently.
"""
import argparse
from fractions import Fraction
from functools import lru_cache
import gzip
import json
from pathlib import Path
import subprocess

from ft_tc_enclosure import I, S, ZERO, ONE, fmt, scaled
from ft_tc_global import P
from ft_tc_global_report import sha, ROOT, OLD, write
from ft_tc_rectangle_nodes import NB, ND, DEGREE, coordinates, roots, sources, compute, demand

ERROR=scaled("1e-8")
CUT=scaled(".30")
END=scaled("1.60")
SEAMS=[-S,scaled("-.6"),scaled("-.2"),S]
DB_ERR=scaled("1e-10")
DDB_ERR=scaled("1e-8")
DD_ERR=scaled("1e-10")
F_ERR=scaled("1e-16")


def budgets():
    """Check the round-number bounds used below, including derivative aliases."""
    demand((NB,ND,DEGREE)==(64,8,40),"unexpected grid")
    def err(m,r,n,order=0):
        # (n+j)^(2*order) / n^(2*order) <= (1+1/n)^(2*order*j)
        ratio=Fraction(n+1,n)**(2*order)/r
        demand(ratio<1,"tail ratio")
        return Fraction(4*m*n**(2*order),r**n)/(1-ratio)
    demand(err(10**15,1024,ND)+2*ND*err(10**24,6,NB)<Fraction(ERROR,S),"value budget")
    demand(err(10**6,1024,ND)+2*ND*err(2*10**8,6,NB)<Fraction(F_ERR,S),"F budget")
    # For beta derivatives split F-IbIdF = (1-Ib)F + Ib(1-Id)F.
    for j,limit in ((1,DB_ERR),(2,DDB_ERR)):
        budget=(err(2*10**8,6,NB,j)+2*NB*NB**(2*j)*err(10**6,1024,ND))*Fraction(7,10)**j
        demand(budget<Fraction(limit,S),f"derivative budget {j}: {float(budget)}")
    budget=(err(10**6,1024,ND,1)+2*ND*ND**2*err(2*10**8,6,NB))*12500
    demand(budget<Fraction(DD_ERR,S),"Delta derivative budget")


@lru_cache(None)
def dct(n):
    """Matrix for the Chebyshev interpolant at roots of T_n."""
    xs=roots(n)
    rows=[[ONE]*n,xs]
    for _ in range(2,n):
        rows.append([2*x*y-z for x,y,z in zip(xs,rows[-1],rows[-2])])
    return [[v*(2 if k else 1)/n for v in row] for k,row in enumerate(rows)]


def transform(data):
    """Transform interval-valued vectors. Accumulate products before rounding."""
    n=len(data)
    w=len(data[0])
    result=[]
    for weights in dct(n):
        l,u=[0]*w,[0]*w
        for weight,vec in zip(weights,data,strict=True):
            a,b=weight.lo,weight.hi
            for i,z in enumerate(vec):
                c,d=z.lo,z.hi
                vals=(a*c,a*d,b*c,b*d)
                l[i]+=min(vals)
                u[i]+=max(vals)
        result.append([I(a//S,-(-b//S)) for a,b in zip(l,u)])
    return result


def matrices(records):
    """Coefficient matrices in order [Delta degree][beta degree][x degree]."""
    names=("W","trace","shift","det","ring","a","a4")
    sizes=[41,41,41,38,41,1,1]
    vals=[]
    for idx,row in enumerate(records):
        t,d=coordinates(*divmod(idx,ND))
        demand(idx==row["index"] and t.pair()==row["T"] and d.pair()==row["delta"],"node identity")
        demand([len(row["values"][name]) for name in names]==sizes,"field degrees")
        vals.append([I(*pair) for k in names for pair in row["values"][k]])
    demand(len(vals)==NB*ND,"missing nodes")
    cols=[transform(vals[i:i+ND]) for i in range(0,len(vals),ND)]
    all_coeffs=[transform([col[k] for col in cols]) for k in range(ND)]
    out={}
    start=0
    for name,n in zip(names,sizes):
        out[name]=[[v[start:start+n] for v in u] for u in all_coeffs]
        start+=n
    return out


def delta_range(mat):
    """Bound the whole second axis by |T_k|<=1."""
    out=[]
    for i,base in enumerate(mat[0]):
        row=[]
        for j,val in enumerate(base):
            r=sum(v[i][j].mag() for v in mat[1:])
            row.append(val+I(-r,r))
        out.append(row)
    return out


def derivative(v):
    # Coefficients in the standard unprimed convention.
    n=len(v)
    b=[ZERO]*(n+2)
    for i in range(n-2,-1,-1):
        b[i]=b[i+2]+2*(i+1)*v[i+1]
    b[0]=b[0]/2
    return b[:n]


def cheb_range(box):
    """Taylor enclosure of each T_i on the first axis for i=0..NB-1."""
    m=I((box.lo+box.hi)//2)
    r=I((box-m).mag())
    vals=[ONE,m]
    for i in range(2,NB):
        vals.append(2*m*vals[-1]-vals[-2])
    out=[]
    diff=ONE-I(box.mag())*I(box.mag())
    slope=diff.sqrt().inv() if diff.lo>0 else None
    for i,val in enumerate(vals):
        # |T'_i| <= min(i^2, i/sqrt(1-s^2)).
        bound=i*i*r.hi
        if slope:
            bound=min(bound,(r*i*slope).hi)
        out.append(I(max(-S,val.lo-bound),min(S,val.hi+bound)))
    return out


def cheb_dot(v,weights):
    return sum((a*b for a,b in zip(v,weights,strict=True)),ZERO)


def topo(data):
    f=[row[0] for row in delta_range(data["a4"])]
    fd=derivative(f)
    fdd=derivative(fd)
    delta=[]
    for i in range(NB):
        c=derivative([row[i][0] for row in data["a4"]])
        r=sum(z.mag() for z in c[1:])
        delta.append((c[0]+I(-r,r))*12500)
    tests=[]
    def visit(lo,hi,kind,level):
        weights=cheb_range(I(lo,hi))
        slope=cheb_dot(delta,weights)+I(-DD_ERR,DD_ERR)
        if kind=="convex":
            b=cheb_dot(fdd,weights)*49/100+I(-DDB_ERR,DDB_ERR)
        else:
            b=cheb_dot(fd,weights)*7/10+I(-DB_ERR,DB_ERR)
        if slope.lo>0 and b.sign()==(-1 if kind=="falling" else 1):
            tests.append(dict(s=[fmt(lo),fmt(hi)],kind=kind,F_delta=slope.pair(),partial=b.pair()))
            return
        demand(level<17,"unresolved quartic derivative")
        mid=(lo+hi)//2
        visit(lo,mid,kind,level+1)
        visit(mid,hi,kind,level+1)
    for a,b,k in zip(SEAMS,SEAMS[1:],("falling","convex","rising")):
        visit(a,b,k,0)
    ends=[cheb_dot(f,cheb_range(I(m)))+I(-F_ERR,F_ERR) for m in (-S,S)]
    demand(all(v.lo>0 for v in ends),"unresolved endpoint sign")
    return dict(tiles=tests,ends=[v.pair() for v in ends])


def fields(polys):
    """Prove either Schur on [0,.30] or the periodic criterion on [0,1.6]."""
    def visit(a,b,depth):
        cell=I(a,b)
        if a>0:
            bound=polys["ring"].interval(cell).lo-ERROR
            if bound>0:
                return [dict(x=cell.pair(),ring=fmt(bound))]
        if b<=CUT:
            vals={k:polys[k].interval(cell).lo-ERROR for k in ("W","shift","trace","det")}
            if min(vals.values())>0:
                return [dict(x=cell.pair(),schur={k:fmt(v) for k,v in vals.items()})]
        if depth>=9:
            return None
        mid=(a+b)//2
        left=visit(a,mid,depth+1)
        if not left:
            return None
        right=visit(mid,b,depth+1)
        return left+right if right else None
    a,b=visit(0,CUT,0),visit(CUT,END,0)
    return a+b if a and b else None


def domain(data):
    """Adaptively cover the beta direction, keeping all Delta values together."""
    by_s={k:list(zip(*delta_range(v))) for k,v in data.items() if k!="a4"}
    def visit(lo,hi,level):
        weights=cheb_range(I(lo,hi))
        a=cheb_dot(by_s["a"][0],weights).lo-ERROR
        if a>S//5:
            p={k:P([cheb_dot(v,weights) for v in vs]) for k,vs in by_s.items() if k!="a"}
            cover=fields(p)
            if cover:
                return [dict(s=[fmt(lo),fmt(hi)],a_lower=fmt(a),fields=cover)]
        demand(level<15,f"field coverage failed {fmt(lo)} {fmt(hi)}")
        m=(lo+hi)//2
        return visit(lo,m,level+1)+visit(m,hi,level+1)
    return visit(-S,S,0)


def contiguous(tiles,key,left,right):
    for row in tiles:
        a,b=map(scaled,row[key])
        demand(left==a<b,"gap or invalid tile")
        left=b
    demand(left==right,"uncovered end")


def evaluate(folder):
    budgets()
    raw,meta=folder/"nodes.jsonl.gz",folder/"nodes.json"
    ref=json.loads(meta.read_text())
    demand(ref["source"]==sources() and ref["sha256"]==sha(raw),"grid provenance")
    demand((ref["NB"],ref["ND"],ref["degree"])==(NB,ND,DEGREE),"grid config")
    with gzip.open(raw,"rt",encoding="ascii") as stream:
        rows=[json.loads(line) for line in stream]
    for idx in (0,256,511):
        demand(rows[idx]==compute(idx),"local replay mismatch")
    data=matrices(rows)
    signs=topo(data)
    print("Topology tiles",len(signs["tiles"]),flush=True)
    tiles=domain(data)
    contiguous(signs["tiles"],"s",-S,S)
    contiguous(tiles,"s",-S,S)
    for row in tiles:
        contiguous(row["fields"],"x",0,END)
    cert=OLD/"certificate.json"
    fold=json.loads(cert.read_text())["folds"]["touch"]
    temps=I(*map(scaled,fold["T"]))
    s=(7/temps-60)/10
    d=I(*map(scaled,fold["delta"]))
    demand(SEAMS[1]<s.lo<=s.hi<SEAMS[2] and scaled(".4001")<d.lo<=d.hi<scaled(".40026"),
           "fold outside the convex strip")
    paths=[raw,meta,Path(__file__).resolve(),cert]
    return dict(seed=None,model=dict(J="-0.2",omega="1"),grid=[NB,ND],
                base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                hashes={p.relative_to(ROOT).as_posix():sha(p) for p in paths},
                T=["0.1","0.14"],delta=["0.4001","0.40026"],fold_s=s.pair(),
                fold_delta=d.pair(),max_error=fmt(ERROR),topology=signs,coverage=tiles)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input",required=True,type=Path)
    ap.add_argument("--output",required=True,type=Path)
    args=ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    doc=evaluate(args.input.resolve())
    print("Global strips",len(doc["coverage"]),sum(len(t["fields"]) for t in doc["coverage"]))
    write(args.output,doc)
