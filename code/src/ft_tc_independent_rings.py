"""Reconstruct the infinite-chain response from closed ring traces alone.

The two analytic eigenvalues issuing from the nonzero spectrum at h=0
are recovered by eliminating all smaller eigenvalues coefficient by
coefficient. No fixed-boundary kernels or Schur bounds are used.
Finite precision, cutoffs and isolated evaluations are diagnostic only.
"""
import argparse
from decimal import Decimal as D, localcontext
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
from math import lcm
from pathlib import Path
import platform
import subprocess

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = ROOT/"results/runs/2027-01-01-ft-tc-global"


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


@lru_cache(maxsize=18)
def orbits(n, order):
    """Index [(Q^p)_ij]_{h^(d+2r)} by dihedral symmetry and transposition.

    The transfer of Q is sparse on this basis. For Hamming distance d,
    powers h^(d+2r) with d+r>order cannot feed back into a retained trace.
    """
    require(2 <= n <= 8 and 1 <= order <= 6, "ring/response size")
    dim = 1 << n

    def rotate(k):
        return ((k << 1) & (dim-1)) | (k >> (n-1))

    def orbit(k):
        forward, backward = k, int(f"{k:0{n}b}"[::-1], 2)
        for _ in range(n):
            yield forward
            yield backward
            forward, backward = rotate(forward), rotate(backward)

    labels = [tuple(orbit(k)) for k in range(dim)]
    index, states = {}, []
    for a in range(dim):
        for b in range(a, dim):
            if (a,b) in index:
                continue
            distance = (a^b).bit_count()
            if distance > order:
                continue
            start = len(states)
            for i,j in zip(labels[a], labels[b]):
                index[i,j] = index[j,i] = start
            states.extend((a,b,distance,r) for r in range(order+1-distance))
    # A sentinel always equal to zero pads rows with fewer neighbours.
    row_data = []
    for a,b,d,r in states:
        neighbours = []
        for bit in range(n):
            w = a ^ (1 << bit)
            e = (w^b).bit_count()
            m = r if e < d else r-1
            if m >= 0 and e+m <= order:
                neighbours.append(index[w,b]+m)
        row_data.append((a,tuple(neighbours+[-1]*(8-len(neighbours)))))
    multiplicity = {}
    for a in range(dim):
        key = index[a,a]
        multiplicity[key] = multiplicity.get(key,0)+1
    bonds = [n-2*(a^rotate(a)).bit_count() for a in range(dim)]
    return row_data,tuple(multiplicity.items()),bonds


def periodic(temp, delta, n, order, digits, stops):
    """Trace coefficients of exp(-beta H_n) at several Taylor cutoffs.

    The two-site ring includes two bonds. The sign of the transverse
    matrix element is flipped by the product of all Pauli z operators.
    """
    require(temp > 0 and stops and min(stops)>0 and digits >= 24,"precision")
    t, d = Fraction(temp), Fraction(delta)
    rows, diagonal, bonds = orbits(n,order)
    energies = [(Fraction(b,5)-d*(2*a.bit_count()-n)/2)/t
                for a,b in enumerate(bonds)]
    flip = 1/(2*t)
    den = lcm(*(v.denominator for v in energies),flip.denominator)
    q = int(flip*den)
    mat = [(int(energies[a]*den), *adj) for a,adj in rows]
    unit = 10**digits
    v = [0]*(len(rows)+1)
    for idx,_ in diagonal:
        v[idx] = unit
    trace = [(1<<n)*unit]+[0]*order
    out = {}
    for p in range(1,max(stops)+1):
        norm = p*den
        half = norm//2
        # Each step rounds to the nearest integer, ties toward +infinity.
        v = [(e*v[i] + q*(v[a]+v[b]+v[c]+v[f]+v[g]+v[h]+v[j]+v[k])+half)//norm
             for i,(e,a,b,c,f,g,h,j,k) in enumerate(mat)]
        v.append(0)
        for k in range(min(order,p//2)+1):
            trace[k] += sum(v[idx+k]*count for idx,count in diagonal)
        if p in stops:
            out[p] = [D(z)/unit for z in trace]
    return out


def power_term(poly, n, k):
    """[x^k] poly(x)^n, with x=h^2."""
    v = [D(1)]+[D(0)]*k
    for _ in range(n):
        v = [sum(poly[j]*v[i-j] for j in range(min(i+1,len(poly))))
             for i in range(k+1)]
    return v[k]


def response(temp, delta, traces, order, offset=0):
    """Use two lengths exceeding k to recover the coefficients at order k."""
    diag = [(D(".2")/temp+s*delta/(2*temp)).exp() for s in (-1,1)]
    gap = ((diag[0]-diag[1])**2+4*(-D(".4")/temp).exp()).sqrt()
    norm = (sum(diag)+gap)/2
    rho = (sum(diag)-gap)/(2*norm)
    require(0<rho<1,"two nonzero simple eigenvalues required")
    plus,minus = [D(1)], [rho]
    def residual(n,k):
        return traces[n][k]/norm**n-power_term(plus,n,k)-power_term(minus,n,k)
    for k in range(1,order+1):
        n = k+1+offset
        a,b = residual(n,k)/n,residual(n+1,k)/(n+1)
        plus.append((b-rho*a)/(1-rho))
        minus.append((a-b)/((1-rho)*rho**(n-1)))
    err = max(abs(residual(n,k)) for n in traces for k in range(min(n,order+1)))
    logs = [D(0)]
    for k in range(1,order+1):
        logs.append(plus[k]-sum((j*logs[j]*plus[k-j] for j in range(1,k)),D(0))/k)
    return [temp*z for z in logs[1:]],err


def reconstruction(t, d, degree, digits=98, stop=246, include_raw=False):
    # The second cutoff changes matrix exponential order independently of
    # the truncation in the physical field. Test another ring pair as well.
    short = stop-36
    runs = {n:periodic(t,d,n,degree,digits,(short,stop)) for n in range(2,degree+3)}
    traces = {n:v[stop] for n,v in runs.items()}
    coeff,err = response(t,d,traces,degree)
    coarse, _ = response(t,d,{n:v[short] for n,v in runs.items()},degree)
    alternate, _ = response(t,d,traces,degree-1,offset=1)
    shift = max(abs(a-b) for a,b in zip(coeff,alternate))
    change = max(abs(a-b) for a,b in zip(coeff,coarse))
    require(max(change,shift,err)<D("1e-55"),"insufficient trace agreement")
    data = dict(digits=digits,cutoffs=[short,stop],coefficients_R=coeff,
                max_coefficient_cutoff_change=change,normalized_trace_residual=err,
                max_lower_order_shifted_pair_change=shift)
    if include_raw:
        data["trace_coefficients"] = traces
    return data


def horner(c,x):
    y = D(0)
    for v in reversed(c):
        y = v+x*y
    return y


def slope(c):
    return [i*c[i] for i in range(1,len(c))]


def compare_box(x,interval):
    return D(interval[0]) <= x <= D(interval[1])


def diagnose(c):
    """Stationary point of the polynomial or the continuous-side control."""
    top = D(".05")**2
    dc = slope(c)
    ddc = slope(dc)
    require(ddc[0]+horner([D(0)]+list(map(abs,ddc[1:])),top)<0,"polynomial not concave")
    normal = 1/(4*c[0].sqrt())
    if dc[0]<0:
        return dict(g_local=normal, probes=[
            dict(h=h, D_local=-h**4*horner(c[1:],h*h))
            for h in map(D,(".001",".01",".03",".05"))])
    lo,hi = D(0),top
    require(dc[0]>0>horner(dc,hi),"stationary point not bracketed")
    for _ in range(226):
        mid = (lo+hi)/2
        if horner(dc,mid)>0:
            lo = mid
        else:
            hi = mid
    x = (lo+hi)/2
    field = x.sqrt()
    gc = 1/(4*horner(c,x).sqrt())
    return dict(g_local=normal, h=field, g=gc, depth=normal-gc, jump=field/(4*gc))


def ring_quartic(temp,delta,digits,stop):
    traces = {n:periodic(temp,delta,n,2,digits,[stop])[stop] for n in range(2,5)}
    return -response(temp,delta,traces,2)[0][1]


def turning_point(peak, step, digits, stop):
    """Solve a4 = tangential derivative of a4 = 0, from rough seeds."""
    u,v = (D(".213"),D(".2574")) if peak else (D(".1256"),D(".40025"))
    h = D(step)
    initial = [u,v]
    history = []
    def value(u,v):
        return ring_quartic(v,u,digits,stop) if peak else ring_quartic(u,v,digits,stop)
    for _ in range(9):
        f = value(u,v)
        left,right = value(u-h,v),value(u+h,v)
        fu = (right-left)/(2*h)
        fv = (value(u,v+h)-value(u,v-h))/(2*h)
        fuu = (right+left-2*f)/(h*h)
        fuv = (value(u+h,v+h)-value(u-h,v+h)-value(u+h,v-h)+value(u-h,v-h))/(4*h*h)
        history.append(dict(u=u,v=v,F=f,Fu=fu))
        if max(abs(f),abs(fu))<D("1e-43"):
            break
        det = fu*fuv-fv*fuu
        u,v = u+(fv*fu-f*fuv)/det,v+(f*fuu-fu*fu)/det
    else:
        raise ArithmeticError("Newton solve did not converge")
    require(fv>0 and fuu>0,"wrong fold orientation")
    t,d = (v,u) if peak else (u,v)
    coeff = reconstruction(t,d,3,digits,stop)["coefficients_R"]
    require(coeff[2]<0,"wrong sextic sign")
    return dict(T=t,delta=d,g_local=1/(4*coeff[0].sqrt()),a6=-coeff[2],Fv=fv,Fuu=fuu,
                C=2*(2*fv/fuu).sqrt(),initial_uv=initial,history=history,step=h,digits=digits,stop=stop)


def correction(peak,turn,step):
    """Solve for the Taylor coefficients of the normal coordinate s(u)."""
    u,v = (turn["delta"],turn["T"]) if peak else (turn["T"],turn["delta"])
    h = D(step)
    @lru_cache(None)
    def f(i,j):
        a,b = u+i*h,v+j*h
        t,d = (b,a) if peak else (a,b)
        return ring_quartic(t,d,turn["digits"],turn["stop"])
    def second(j):
        return f(1,j)-2*f(0,j)+f(-1,j)
    a = (f(0,1)-f(0,-1))/(2*h)
    b = second(0)/(2*h*h)
    c = (f(2,0)-2*f(1,0)+2*f(-1,0)-f(-2,0))/(12*h**3)
    e = (f(2,0)-4*f(1,0)+6*f(0,0)-4*f(-1,0)+f(-2,0))/(24*h**4)
    uv = (f(1,1)-f(1,-1)-f(-1,1)+f(-1,-1))/(4*h*h)
    uuv = (second(1)-second(-1))/(4*h**3)
    vv = (f(0,1)+f(0,-1)-2*f(0,0))/(2*h*h)
    q2 = b/a
    q3 = (c-uv*q2)/a
    q4 = (e-uv*q3-uuv*q2+vv*q2*q2)/a
    k = 5*q3*q3/(8*q2**3)-q4/(2*q2*q2)
    return dict(step=h,q2=q2,q3=q3,q4=q4,K=k)


def validate_fold(name,prior,expected):
    peak = name=="peak"
    coarse = turning_point(peak,"1e-14",90,230)
    fine = turning_point(peak,"1e-22",110,246)
    drift = {k:abs(fine[k]-coarse[k]) for k in ("T","delta","g_local","C")}
    for k in ("T","delta","g_local"):
        require(compare_box(fine[k],prior[k]),"fold coordinate mismatch")
    require(compare_box(fine["C"],expected["C"]),"leading amplitude mismatch")
    first,second = correction(peak,coarse,"1e-8"),correction(peak,fine,"1e-13")
    require(compare_box(second["K"],expected["K"]),"fold correction mismatch")
    return dict(coarse=coarse,fine=fine,changes=drift,corrections=[first,second],
                K_change=abs(first["K"]-second["K"]))


def validate_root(row):
    ts,ds = list(map(D,row["T"])),list(map(D,row["delta"]))
    require((ts[0]==ts[1])!=(ds[0]==ds[1]),"only line roots here")
    vals = [ring_quartic(t,d,98,246) for t,d in zip(ts,ds)]
    require(vals[0]*vals[1]<0,"no sign change at stored bracket")
    t,d = sum(ts)/2,sum(ds)/2
    c = reconstruction(t,d,3)["coefficients_R"]
    require(c[2]<0 and compare_box(-c[2],row["local"]["a6"]),"sextic disagreement")
    return dict(source=row["source_label"],T=ts,delta=ds,a4_at_ends=vals,a6_at_midpoint=-c[2])


def control(row):
    t,d = D(row["T"][0]),D(row["delta"][0])
    degree = 5 if t<D(".2") else 4
    data = reconstruction(t,d,degree)
    c = data["coefficients_R"]
    for i,k in enumerate(("a2","a4","a6")):
        require(compare_box(-c[i],row["local"][k]),"zero-field control mismatch")
    require(c[1]<0,"unexpected sign at control")
    probes = [diagnose(c[:i]) for i in range(3,degree+1)]
    require(all(z["D_local"]>0 for q in probes for z in q["probes"]),"control instability")
    return dict(T=t,delta=d,ring=data,truncations=probes)


def inside(row,prior):
    t,d = D(row["T"]),D(row["delta"])
    require(t==D(prior["T"]) and d==D(prior["delta"]),"target changed")
    coarse = reconstruction(t,d,6,78,220)
    data = reconstruction(t,d,6,104,252,True)
    c = data["coefficients_R"]
    require(all(compare_box(x,ref) for x,ref in zip(c,prior["coefficients_R"],strict=True)),
            "ring and open coefficients disagree")
    stages = [dict(order=k,**diagnose(c[:k])) for k in range(3,7)]
    last = stages[-1]
    compare = ("h","g","depth","jump","g_local")
    require(all(compare_box(last[key],row[key]) for key in compare),"coexistence mismatch")
    alt = diagnose(coarse["coefficients_R"])
    return dict(T=t,delta=d,coarse=coarse,ring=data,truncations=stages,
                arithmetic_change={key:abs(last[key]-alt[key]) for key in compare},
                order_change={key:abs(last[key]-stages[-2][key]) for key in compare})


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def evaluate():
    files = {name:ARCHIVE/(name+".json") for name in
             ("summary","pocket","touch","continuous","correction")}
    source = Path(__file__).resolve()
    hashes = {p.relative_to(ROOT).as_posix():digest(p) for p in [source,*files.values()]}
    base = subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip()
    doc = {k:json.loads(p.read_bytes()) for k,p in files.items()}
    require(all(v["base"]==doc["summary"]["base"] for v in doc.values()),"source context")
    tests = doc["continuous"]["rows"]+doc["touch"]["rows"]
    folds = {}
    for key in ("peak","touch"):
        folds[key] = validate_fold(key,doc["summary"]["folds"][key],doc["correction"][key])
        print(key,folds[key]["corrections"][-1]["K"],flush=True)
    roots = [validate_root(row) for row in tests if row["mode"]=="root"
             and row["source_label"] not in folds]
    controls = [control(row) for row in tests if row["mode"]=="positive"]
    print("line roots",len(roots),"controls",len(controls),flush=True)
    coexistence = []
    for row,prior in zip(doc["summary"]["joined"],doc["pocket"]["rows"],strict=True):
        coexistence.append(inside(row,prior))
        print(row["delta"],coexistence[-1]["truncations"][-1]["depth"],flush=True)
    require((len(roots),len(controls),len(coexistence))==(27,15,4),"missing point")
    require(all(digest(ROOT/k)==v for k,v in hashes.items()),"input drift")
    return dict(seed=None, J="-0.2", omega="1",base=base, python=platform.python_version(),
                hashes=hashes, decimal_precision=100,
                method="periodic traces at n=k+1,k+2 and rank-two spectral elimination",
                scope="independent small-field diagnostics only; no interval or global bounds",
                folds=folds,roots=roots,controls=controls,coexistence=coexistence)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    output = parser.parse_args().output
    if output.exists():
        raise FileExistsError(output)
    with localcontext() as ctx:
        ctx.prec = 100
        report = evaluate()
    output.parent.mkdir(parents=True,exist_ok=True)
    with output.open("x",encoding="utf8",newline="\n") as stream:
        json.dump(report,stream,indent=2,default=str)
        stream.write("\n")
