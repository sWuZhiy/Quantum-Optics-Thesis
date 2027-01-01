"""Numerical diagnostic for He (2026), four-level reference case.

Independent evaluation of the two doublets. Model parameters and checkpoints
come from the public Zenodo release, not from FT-TC or an imported program.
The maxima along the primary heating boundary are our own reconstruction.
"""
import argparse
import hashlib
import json
from math import sqrt
from pathlib import Path
import platform
import subprocess

import numpy as np
import scipy
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
# (pair centre, half gap) in hbar=k_B=omega_c=1. Both matrix elements are b.
CENTRES = np.array([.73, .73, .385, .385])
HALF = np.array([.73, .73, .085, .085])
SIGN = np.array([-1., 1., -1., 1.])
B = .8
H0 = np.array([0., 1.46, .30, .47])
GRIDS = ((256, 64), (512, 128), (1024, 256))
SOURCE = {
    "doi": "10.1088/1361-6455/aed068",
    "archive": "https://doi.org/10.5281/zenodo.24356819",
    "url": "https://zenodo.org/api/records/24356819/files/Data_and_Code_v2.zip/content",
    "sha256": "f44c760079a2c658d8400d4e2bf7839b32a473adae7a87a5b66e59a1cb12fdd3",
    "metadata": "Shu He, Data and code for Heating-induced equilibrium superradiance "
                "in multilevel systems, v2.0.0, CC BY 4.0. README.md, four_level/core.py, "
                "data/summary.json (four, lower_endpoint, tricritical, preempted_c4_root, "
                "cuts and coexistence), Figs. 2 and D1.",
}
# Rounded from data/summary.json for external checks only, not root inputs.
EXPECTED = dict(endpoint_T=.04407131238, endpoint_lambda=.75212859812,
                endpoint_q=.735220830, tcp_T=.093257391514, tcp_lambda=.680578699293,
                tcp_c6=.3008856428, masked_T=.05708018713, masked_M=.46100521357,
                masked_local=.45450660917, entry62=.14024530381, exit62=.30325228044,
                entry70=.08178985236, exit70=.49475114494, jump70=.32256848946,
                entropy70=.24524922286, heat70=.02005889773)


def require(test, what):
    if not test:
        raise ArithmeticError(what)


def moments(e, t):
    w = np.exp(-e/t)
    return w/w.sum(axis=-1, keepdims=True)


def free_ed(x, t):
    """Alternative evaluation via a full 4x4 eigensystem at selected points."""
    y = B*sqrt(x)
    matrix = np.diag(H0)+np.diag([y, 0, y], 1)+np.diag([y, 0, y], -1)
    levels = np.linalg.eigvalsh(matrix)
    f = -t*np.logaddexp.reduce(-levels/t)
    u = moments(levels, t) @ levels
    return float(f), float(u)


class Doublets:
    def __init__(self, t, n=256):
        require(.03 <= t <= .60 and n >= 32, "temperature or mesh outside diagnostic")
        self.t = t
        p = self.p = moments(H0, t)
        a = SIGN*B**2/(2*HALF)
        b = -SIGN*B**4/(4*HALF**3)
        c = 3*SIGN*B**6/(8*HALF**5)
        da = a-p@a
        self.local = float(-p@a)
        self.c4 = float((p@b - p@(da*da)/t)/2)
        self.c6 = float((p@c - 3*p@(da*b)/t + p@(da**3)/t**2)/6)
        # |f(q)-f(0)| <= b |q|, hence no better field past this limit.
        self.qmax = 1.01*B/self.local
        self.mesh = np.linspace(0., self.qmax, n+1)**2

    def values(self, x):
        """R and -f_x for x>0. Rationalized energy shifts avoid logZ subtraction."""
        y = np.asarray(x)[..., None]
        z = np.sqrt(HALF**2+B**2*y)
        change = SIGN*B**2*y/(z+HALF)
        growth = np.expm1(-change/self.t)
        ratio = np.sum(self.p*growth, axis=-1)
        gain = self.t*np.log1p(ratio)
        neg_slope = -np.sum(self.p*(growth+1)*SIGN*B**2/(2*z), axis=-1)/(1+ratio)
        return gain/x, neg_slope

    def derivative(self, x):
        if x == 0:
            return -self.c4
        r, a = self.values(x)
        return float((a-r)/x)

    def maxima(self):
        x = self.mesh[1:]
        r, a = self.values(x)
        grad = np.r_[-self.c4, (a-r)/x]
        result = []
        for i in np.flatnonzero((grad[:-1] > 0) & (grad[1:] <= 0)):
            z = brentq(self.derivative, *self.mesh[i:i+2], xtol=1e-14)
            result.append((float(self.values(z)[0]), z))
        return result

    def response(self):
        return max([(self.local, 0.)]+self.maxima())

    def advantage(self):
        peaks = self.maxima()
        require(peaks, "no competing finite maximum")
        return max(peaks)[0]-self.local

    def row(self):
        """The finite-q stationary branch, including its endpoint limit."""
        peaks = self.maxima()
        require(len(peaks) == 1, "unresolved finite maxima")
        m, x = peaks[0]
        require(m >= self.local-1e-12, "not on the primary coexistence arc")
        t, p = self.t, self.p
        z = np.sqrt(HALF**2+B**2*x)
        e = CENTRES+SIGN*z
        w = moments(e, t)
        a = SIGN*B**2/(2*z)
        b = -SIGN*B**4/(4*z**3)
        du = e-w@e
        da = a-w@a
        heat = float(w@e-p@H0+x*m)
        mt = heat/(t*x)
        bx = float(-w@b+w@(da**2)/t)
        bt = float(-w@(da*du)/t**2)
        require(heat > 0 and bx < 0, "unstable or wrong heating direction")
        dx = (mt-bt)/bx
        cv = float((w@(du**2)-p@((H0-p@H0)**2))/t**2)
        dq = cv+heat/t+t*bt*dx
        dp = dx*m+x*mt
        return dict(T=t, coupling=.5/sqrt(m), M=m, local=self.local, q=sqrt(x),
                    q_over_lambda=2*sqrt(m*x), phi=sqrt(m*x), Q=heat, entropy=heat/t,
                    dx_dT=dx, dphi2_dT=dp, dQ_dT=dq, Q_over_phi2=heat/(x*m),
                    d_ratio_dT=(dq-heat*dp/(x*m))/(x*m), M_T=mt,
                    residual=abs(self.derivative(x)*x))

    def ed_check(self, row):
        x = row["q"]**2
        f0, u0 = free_ed(0., self.t)
        f, u = free_ed(x, self.t)
        return max(abs(f-f0+x*row["M"]), abs((u-u0)-(f-f0)-row["Q"]))


def analyse(n, steps):
    require(steps >= 16, "too few temperature segments")
    def model(t):
        return Doublets(t, n)
    def solve(f, a, b):
        return brentq(f, a, b, xtol=2e-14)
    te = solve(lambda t: model(t).advantage(), .041, .048)
    tp, tt = [solve(lambda t: model(t).c4, a, b) for a, b in ((.05, .065), (.08, .11))]
    ce = model(te).row()
    false = model(tp).row()
    tcp = model(tt)
    # At the tricritical threshold the quartic zero is exact only in the limit.
    require(tcp.c6 > 0 and tcp.response()[0]-tcp.local < 1e-11, "preempted upper zero")
    require(false["M"]-false["local"] > .006, "unexpected lower zero")
    probes = [model(te+dt).advantage() for dt in (-1e-5, 1e-5)]
    require(probes[0] < 0 < probes[1], "endpoint exchange")
    cuts = {}
    for lam, a, b in ((.62, .12, .16), (.70, .07, .09)):
        def diff(t):
            return model(t).response()[0]-.25/lam**2
        tin, tout = solve(diff, a, b), solve(diff, .25, .57)
        require(model(tout).response()[1] == 0, "unexpected exit")
        require((model(tin).response()[1] == 0) == (lam == .62), "wrong entry")
        cuts[str(lam)] = dict(entry=tin, exit=tout)
    case = model(cuts["0.7"]["entry"]).row()
    check = dict(endpoint_T=te, endpoint_lambda=ce["coupling"], endpoint_q=ce["q"],
                 tcp_T=tt, tcp_lambda=.5/sqrt(tcp.local), tcp_c6=tcp.c6, masked_T=tp,
                 masked_M=false["M"], masked_local=false["local"],
                 entry62=cuts["0.62"]["entry"], exit62=cuts["0.62"]["exit"],
                 entry70=case["T"], exit70=cuts["0.7"]["exit"], jump70=case["q"],
                 entropy70=case["entropy"], heat70=case["Q"])
    drift = {k: check[k]-v for k, v in EXPECTED.items()}
    require(max(map(abs, drift.values())) < 1e-7, "external checkpoint mismatch")
    # Separate the change of the optimizing field from the heat computation.
    xref = EXPECTED["jump70"]**2
    t70 = case["T"]
    f0, u0 = free_ed(0., t70)
    f, u = free_ed(xref, t70)
    reference_heat = (u-u0)-(f-f0)
    require(abs(reference_heat-EXPECTED["heat70"]) < 1e-10, "heat at archived field")
    rows = [model(t).row() for t in np.linspace(te, tt, steps+1)[:-1]]
    require(max(r["dphi2_dT"] for r in rows) < 0 and max(r["dx_dT"] for r in rows) < 0,
            "extra displacement extremum")
    slopes = np.array([r["dQ_dT"] for r in rows])
    ids = np.flatnonzero(slopes[:-1]*slopes[1:] <= 0)
    require(len(ids) == 1 and slopes[0] > 0 > slopes[-1], "heat extremum count")
    i = ids[0]
    tq = solve(lambda t: model(t).row()["dQ_dT"], rows[i]["T"], rows[i+1]["T"])
    peak = model(tq).row()
    require(peak["Q"] > ce["Q"] and peak["coupling"] < ce["coupling"], "peak ordering")
    ed = max(model(r["T"]).ed_check(r) for r in rows+[case, peak])
    require(ed < 1e-12, "matrix cross-check")
    return dict(field_segments=n, temperature_segments=steps, checkpoints=check,
                error_against_rounded_archive=drift, endpoint_advantage_probes=probes,
                heat_at_archived_jump70=reference_heat,
                endpoint=ce, heat_peak=peak, masked_quartic_zero=false,
                separation=ce["coupling"]-peak["coupling"],
                derivative_ranges={k:[min(r[k] for r in rows), max(r[k] for r in rows)]
                                   for k in ("dx_dT", "dphi2_dT", "dQ_dT", "M_T", "d_ratio_dT")},
                max_ed_residual=ed, max_stationarity=max(r["residual"] for r in rows),
                sample=rows[::steps//16])


def run():
    levels = [analyse(n, steps) for n, steps in GRIDS]
    spans = {k:float(np.ptp([r["heat_peak"][k] for r in levels]))
             for k in ("T", "coupling", "Q", "phi")}
    require(max(spans.values()) < 1e-9, "grid sensitivity")
    src = Path(__file__).resolve()
    return dict(seed=None, base=subprocess.check_output(
        ["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
        hashes={src.relative_to(ROOT).as_posix():hashlib.sha256(src.read_bytes()).hexdigest()},
        python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
        source=SOURCE, archive_reference_rounded=EXPECTED,
        parameters=dict(energies=H0.tolist(), b=B, K=.25, D=0, hbar=1, kB=1, omega=1),
        domain="Primary heating entry from critical endpoint to tricritical point. "
               "phi=q/(2 lambda) in our normalization, not q. Sample omits the TCP.",
        scope="Numerical diagnosis only. A mesh can miss narrow stationary branches. "
              "Peak locations and heat curve are our calculations, not attributed to He.",
        levels=levels, intergrid_heat_peak_spread=spans)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    path = parser.parse_args().output
    if path.exists():
        raise FileExistsError(path)
    result = run()
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    row = result["levels"][-1]
    print(row["heat_peak"], row["separation"], result["intergrid_heat_peak_spread"])
