"""Exact 1D TFIM benchmark for the Delta=0 end of the FT-TC tricritical line.

At Delta=0 the matter chain
    H_spin(h) = J sum sz_i sz_{i+1} + (h/2) sum sx_i,   J = -0.2
is the exactly solvable 1D transverse-field Ising chain (free fermions):
    eps_k = 2 sqrt(Jz^2 + Jx^2 - 2 Jz Jx cos k),  Jz = |J|, Jx = h/2,
    f(T,h) = -(T/2pi) int_0^{2pi} ln[2 cosh(eps_k/(2T))] dk.
We evaluate a2,a4,a6 from f, locate the a4=0 root T_upper(0), and for T below it
solve the exact first-order coexistence (D=0 and dD/dh=0) to get g_equal(T),
h*, phi* and the depth g_local - g_equal.  At T above T_upper no interior
minimum should exist (continuous onset at g_local).
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

JZ = 0.2          # |J|, J=-0.2 (ferromagnetic z-z)
OMEGA = 1.0
N_K = 40000


def _eps(k, h):
    jx = abs(h) / 2.0
    return 2.0 * np.sqrt(JZ ** 2 + jx ** 2 - 2.0 * JZ * jx * np.cos(k))


def f_exact(T, h):
    k = np.linspace(0.0, 2.0 * np.pi, N_K, endpoint=False)
    eps = _eps(k, h)
    return float(-T * np.mean(np.log(2.0 * np.cosh(eps / (2.0 * T)))))


def df_dh(T, h):
    """d f / d h for h > 0."""
    k = np.linspace(0.0, 2.0 * np.pi, N_K, endpoint=False)
    jx = h / 2.0
    s = np.sqrt(JZ ** 2 + jx ** 2 - 2.0 * JZ * jx * np.cos(k))
    eps = 2.0 * s
    deps_dh = (2.0 * jx - 2.0 * JZ * np.cos(k)) / (2.0 * s)
    return float(-0.5 * np.mean(np.tanh(eps / (2.0 * T)) * deps_dh))


def coefficients(T):
    hs = np.array([0.004, 0.006, 0.008, 0.010, 0.012, 0.016])
    f0 = f_exact(T, 0.0)
    y = np.array([f_exact(T, h) - f0 for h in hs])
    A = np.vstack([hs ** (2 * k) for k in (1, 2, 3, 4)]).T
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    return float(c[0]), float(c[1]), float(c[2])


def t_upper(T_lo=0.10, T_hi=0.25):
    lo, hi = T_lo, T_hi
    flo, fhi = coefficients(lo)[1], coefficients(hi)[1]
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        fm = coefficients(mid)[1]
        if (fm > 0) == (fhi > 0):
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return 0.5 * (lo + hi)


def coexistence(T, h_guess=None):
    """Solve D(h;g)=0 and dD/dh=0 at fixed T (Delta=0)."""
    from scipy.optimize import brentq

    f0 = f_exact(T, 0.0)

    def slope(h):
        delta = f_exact(T, h) - f0
        g2 = OMEGA * h * h / (16.0 * (-delta))   # D=0 requires delta<0
        return OMEGA * h / (8.0 * g2) + df_dh(T, h)

    grid = np.concatenate([np.linspace(0.02, 0.2, 60), np.linspace(0.2, 1.2, 80)])
    vals = [slope(float(h)) for h in grid]
    root = None
    for i in range(len(grid) - 1):
        if vals[i] == 0.0 or vals[i] * vals[i + 1] < 0:
            root = brentq(slope, float(grid[i]), float(grid[i + 1]), xtol=1e-12)
            break
    if root is None:
        raise RuntimeError("no coexistence root at T=%g" % T)
    h = root
    delta = f_exact(T, h) - f0
    g = math.sqrt(OMEGA * h * h / (16.0 * (-delta)))
    return dict(T=T, h=h, g_equal=g, phi=h / (4.0 * g), depth_below_g_local=None,
                delta_f=delta)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    t_upper_ref = None
    out = dict(model="Delta=0 exact 1D TFIM free-fermion integral", J=-0.2, omega=1.0,
               rows=[])
    Tu = t_upper()
    c = coefficients(Tu)
    gl_tu = math.sqrt(-OMEGA / (16.0 * c[0]))
    out["T_upper_a4_root"] = Tu
    out["T_upper_coefficients"] = dict(a2=c[0], a4=c[1], a6=c[2], g_local=gl_tu)
    # exact first-order coexistence below T_upper
    for T in [0.06, 0.08, 0.10, 0.12, 0.14, 0.15, 0.16, 0.17]:
        row = coexistence(T)
        cT = coefficients(T)
        gl = math.sqrt(-OMEGA / (16.0 * cT[0]))
        row["g_local"] = gl
        row["depth_below_g_local"] = gl - row["g_equal"]
        row["a2"], row["a4"], row["a6"] = cT
        pred = gl * cT[1] ** 2 / (8.0 * cT[2] * abs(cT[0])) if cT[2] > 0 else None
        row["depth_landau_prediction"] = pred
        out["rows"].append(row)
    # above T_upper: sample D(h) at g=g_local to show continuous onset (no interior min)
    probes = []
    for T in [0.170, Tu, 0.180, 0.200]:
        cT = coefficients(T)
        gl = math.sqrt(-OMEGA / (16.0 * cT[0]))
        hs = np.linspace(0.0, 0.50, 201)
        f0 = f_exact(T, 0.0)
        d = [OMEGA * h * h / (16.0 * gl * gl) + f_exact(T, h) - f0 for h in hs]
        probes.append(dict(T=T, a4=cT[1], g_local=gl, D_min_at_local=float(min(d)),
                           h_at_Dmin=float(hs[int(np.argmin(d))])))
    out["above_and_near"] = probes
    print(json.dumps(out, indent=2))
    if a.out:
        Path(a.out).write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
