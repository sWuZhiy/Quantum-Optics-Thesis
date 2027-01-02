"""Independent open-chain check of low-field coexistence peaks.

No periodic tables enter the open-chain estimates. Only the final numbers are
compared with a previous periodic calculation and a bounded reference section.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
if __name__ == "__main__":
    for k in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[k] = "1"

import numpy as np
from numpy.polynomial import Chebyshev
import scipy
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parents[2]
RINGS = ROOT / "results/runs/2027-01-01-ft-tc-scaleup/field/scan.json"
ANCHOR = ROOT / "results/runs/2027-01-02-ft-tc-crossing/strip/low-direct.json"
DEG = 16
LENGTHS = (6, 7, 8, 9, 10, 11)
ENDS = {".398": .046, ".395": .07, ".39": .090, ".38": .13,
        ".37": .16, ".36": .19, ".35": .225}
LONG = (".39", ".35")
TEMPS = [i/400 for i in range(105)] + [.28, .3, .35, .4, .5, .75, 1.]


def require(v, reason):
    if not v:
        raise ValueError(reason)


def blocks(n, delta):
    """Even/odd under open-chain reflection. Spin convention bit 0 -> -z."""
    basis = np.arange(1 << n)
    reverse = np.zeros_like(basis)
    spins = []
    for j in range(n):
        bit = (basis >> j) & 1
        reverse = 2 * reverse + bit
        spins.append(2 * bit - 1)
    z = np.array(spins)
    diag = -.2 * (z[1:] * z[:-1]).sum(axis=0) + .5 * delta * z.sum(axis=0)
    pairs = basis[basis < reverse]
    fixed = basis[basis == reverse]
    sectors = []
    for sign in (1, -1):
        reps = np.r_[pairs, fixed] if sign == 1 else pairs
        source = np.r_[reps, reverse[pairs]]
        target = np.r_[np.arange(len(reps)), np.arange(len(pairs))]
        w = np.r_[np.ones(len(reps)), np.full(len(pairs), sign)]
        w[:len(pairs)] /= np.sqrt(2)
        w[len(reps):] /= np.sqrt(2)
        u = coo_matrix((w, (source, target)), shape=(1 << n, len(reps))).tocsr()
        transverse = u.T @ sum(u[basis ^ (1 << i)] for i in range(n))
        sectors.append((diag[reps], .5 * transverse.toarray()))
    return sectors


def spectrum(n, delta, grid):
    """All open-chain energies. Verify the first two power sums for each x."""
    sectors = blocks(n, delta)
    data = []
    for x in grid:
        levels = []
        for diag, a in sectors:
            if not x:
                levels.append(diag)
                continue
            h = np.array(a, order="F") * np.sqrt(x)
            h[np.diag_indices(len(diag))] += diag
            levels.append(eigvalsh(h, driver="evd", overwrite_a=True, check_finite=False))
        e = np.sort(np.concatenate(levels))
        require(len(e) == 1 << n and abs(e.mean()) < 2e-13, "trace")
        require(abs(np.mean(e*e) - .04*(n-1) - n*(delta**2+x)/4) < 1e-11, "power sum")
        data.append(e)
    return np.asarray(data)


def thermal(e, t):
    """Total pressure, T times entropy, heat capacity. Ground energy shifted out."""
    p0 = -e[:, 0]
    if t == 0:
        return np.array([p0, 0*p0, 0*p0])
    a = e + p0[:, None]
    w = np.exp(-a/t)
    z = np.sum(w, axis=1)
    mean = np.sum(a*w, axis=1)/z
    c = (np.sum(a*a*w, axis=1)/z - mean*mean)/(t*t)
    log = t*np.log(z)
    return np.array([p0+log, log+mean, c])


def field_nodes(end):
    inner = end * (.5-.5*np.cos(np.pi*np.arange(DEG+1)/DEG))
    outer = np.geomspace(end, 7., 19)[1:]
    return np.r_[inner, outer]


def quotient(z, d):
    """Interpolate D(x)/x at all strictly positive inner points."""
    return Chebyshev.fit(z, d/z, deg=len(z)-1, domain=[0., z[-1]])


def station(grid, long, short, t, stride=1):
    d = thermal(long,t) - thermal(short,t)
    d -= d[:, :1].copy()
    take = slice(stride, DEG+1, stride)
    z = grid[take]
    pressure, entropy, heat = [quotient(z, v[take]) for v in d]
    candidates = [0., z[-1]]
    candidates.extend(r.real for r in pressure.deriv().roots()
                      if abs(r.imag)<1.e-8 and 0.<r.real<z[-1])
    x = max(candidates, key=pressure)
    m = pressure(x)
    far = np.max(d[0, DEG:]/grid[DEG:])
    require(m>far and x<z[-1], "enlarge inner field panel")
    out = dict(T=t, x=x, P=m*x, Q=entropy(x)*x, g=1/(4*np.sqrt(m)),
               advantage=m-pressure(0.), gap_to_outer=m-far, inner_stationary=len(candidates)-2)
    if x>0 and t>0:
        second = pressure.deriv(2)(x)
        require(second<0, "degenerate stationary point")
        dx = -entropy.deriv()(x)/(t*second)
        dq = x*(heat(x)+entropy(x)/t)+(entropy(x)+x*entropy.deriv()(x))*dx
        out.update(dP=m*dx+out["Q"]/t, dQ=dq)
    return out


def split_peaks(at, temperatures):
    """Locate sampled maxima, solve for their stationary points and compare thresholds."""
    curve = [at(t) for t in temperatures]
    p0 = curve[0]["P"]
    maxima = {}
    for key in ("P", "Q"):
        best = int(np.argmax([r[key] for r in curve]))
        require(0 < best < len(curve)-1, "sampled boundary peak")
        a, b = curve[best-1], curve[best+1]
        require(a["d"+key] > 0 > b["d"+key], "peak derivative bracket")
        t = brentq(lambda t: at(t)["d"+key], a["T"], b["T"], xtol=2e-12)
        maxima[key] = dict(at(t), bracket=[a["T"], b["T"]])
    p, q = maxima["P"], maxima["Q"]
    require(p["T"] < q["T"] and p["P"] > p0 and q["Q"] > p["Q"] > 0, "peak order")
    def share(ref):
        def mismatch(t):
            rec = at(t)
            return (rec["P"]-ref)/(p["P"]-ref) - rec["Q"]/q["Q"]
        t = brentq(mismatch, p["T"], q["T"], xtol=2e-12)
        r = at(t)
        return dict(r, fraction=r["Q"]/q["Q"], excess=r["P"]-p0)
    # This is a sampled check of the branch between the two peaks, not a global proof.
    selected = [r for r in curve if p["T"] < r["T"] < q["T"]]
    require(selected and all(r["dP"] < 0 < r["dQ"] for r in selected), "tradeoff")
    joint, lift = share(0.), share(p0)
    return dict(T_P=p["T"], T_Q=q["T"], peak_P=p["P"], peak_Q=q["Q"],
                dT=q["T"]-p["T"], dg=p["g"]-q["g"], P0=p0, increase=p["P"]-p0,
                peaks=maxima, joint=joint, lift=lift, gain_at_Q=q["P"]-p0,
                min_gap=min(r["gap_to_outer"] for r in curve), curve=curve)


def compare(label, results, old, reference):
    """The field-independent reference values are read only after the search."""
    last = results[-1]
    keys = ("T_P", "T_Q", "peak_P", "peak_Q", "dT", "dg")
    def diff(other):
        return {k:last[k]-other[k] for k in keys}
    comparison = dict(length=diff(results[-3]), order=diff(results[-2]))
    if label == ".398":
        targets = {k:reference["values"][k] for k in keys}
        comparison["anchor"] = targets
        comparison["outside_by"] = {k:max(0., float(u)-last[k], last[k]-float(v))
                                    for k,(u,v) in targets.items()}
    else:
        ring = next(r for r in old["cases"] if r["label"] == "0"+label)["accelerated"][-1]
        other = dict(T_P=ring["P_peak"]["T"], T_Q=ring["Q_peak"]["T"],
                     peak_P=ring["P_peak"]["P"], peak_Q=ring["Q_peak"]["Q"],
                     dT=ring["dT"], dg=ring["dg"])
        comparison.update(periodic_n=ring["n"], periodic=other, minus_periodic=diff(other),
                          lift_minus_periodic=last["increase"]-ring["increase"])
    return comparison


def check(label, sizes, old, reference):
    grid = field_nodes(ENDS[label])
    short = spectrum(sizes[0],float(label),grid)
    results = []
    for n in sizes[1:]:
        long = spectrum(n,float(label),grid)
        for stride in (2, 1):
            def at(t):
                return station(grid,long,short,t,stride)
            data = split_peaks(at, TEMPS)
            if n != sizes[-1] or stride != 1:
                data.pop("curve")
            results.append(dict(n=n,degree=DEG//stride,**data))
        short = long
        print(label, n, *[float(data[k]) for k in ("T_P","T_Q","increase")],
              float(data["joint"]["fraction"]),float(data["lift"]["fraction"]),flush=True)
    comparison = compare(label,results,old,reference)
    return dict(delta=label,grid=grid.tolist(),results=results,comparison=comparison)


def run():
    old = json.loads(RINGS.read_bytes())
    reference = json.loads(ANCHOR.read_bytes())
    require(old["passed"] and reference["passed"], "benchmark records")
    data = [check(tag, LENGTHS + ((12,) if tag in LONG else ()), old, reference)
            for tag in ENDS]
    return dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                hashes={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in (Path(__file__).resolve(),RINGS,ANCHOR)},
                J=-.2, omega=1., seed=None, driver="evd", threads=1, rows=data, passed=True,
                scope="Open-chain pressure differences. Discrete field and temperature checks only.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(result,out,allow_nan=False,indent=2)
        out.write("\n")
