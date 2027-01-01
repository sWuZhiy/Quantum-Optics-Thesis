"""N=12 fallback with explicit non-BLAS Gibbs contractions and progress."""
import argparse
import faulthandler
import hashlib
import json
import os
from pathlib import Path
import sys
import time

if __name__ == "__main__":
    faulthandler.enable(file=sys.stderr, all_threads=True)
    for option in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                   "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[option] = "1"
    print("faulthandler enabled, coretype", os.environ.get("OPENBLAS_CORETYPE"), flush=True)

import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq

import ft_tc_deep_light as sweep
import ft_tc_deep_light12_safe as safe
from ft_tc_deep_light import (CASES, ORDER, WINDOWS, contrast, decimal_contrast,
                              distance, require, subtract, weights)


def dot(a, b):
    a, b = np.asarray(a), np.asarray(b)
    left = "j" if a.ndim == 1 else "ij"
    right = "j" if b.ndim == 1 else "jk"
    return np.einsum(left+","+right, a, b, optimize=False)


def peak_positions(rho, n):
    def density(x):
        q = np.asarray(x)*np.sqrt(2*n)
        u = np.empty((len(rho),)+q.shape)
        u[0] = np.pi**(-.25)*np.exp(-q*q/2)
        u[1] = np.sqrt(2)*q*u[0]
        for k in range(1, len(rho)-1):
            u[k+1] = (np.sqrt(2)*q*u[k]-np.sqrt(k)*u[k-1])/np.sqrt(k+1)
        du = -q*u
        for k in range(1, len(rho)):
            du[k] += np.sqrt(2*k)*u[k-1]
        v = dot(rho, u)
        return np.sqrt(2*n)*np.sum(v*u, axis=0), 4*n*np.sum(v*du, axis=0)
    grid = np.linspace(0., 4., 4001)
    p, grad = density(grid)
    require(abs((2*p.sum()-p[0]-p[-1])/1000-1) < 1e-10, "density mass")
    peaks = [0.] if grad[1] < 0 else []
    for i in np.where((grad[:-1] > 0) & (grad[1:] <= 0))[0]:
        x = brentq(lambda y:density(y)[1], grid[i], grid[i+1])
        if density(x)[0] > 1.e-8*np.max(p):
            peaks.append(x)
    return peaks


def coefficients(gaps, p, values, order):
    """Coefficients in u=(T-T0)/T0 via a normalized Gibbs series."""
    series = np.empty((order+1, values.shape[1]))
    norm = np.empty(order+1)
    before = np.zeros_like(gaps)
    current = p
    for r in range(order+1):
        norm[r] = current.sum()
        series[r] = dot(current, values) - dot(norm[1:r+1], series[:r][::-1])
        before, current = current, ((gaps-2*r)*current-(r-1)*before)/(r+1)
    return series


def taylor(s, t, order=ORDER):
    p = s.probabilities(t)
    coeff = coefficients((s.e-s.e.min())/t, p, s.values, order)
    # Uncoupled oscillator. At these temperatures the 128-level truncation
    # is immaterial, also checked against the Bose function and its slope.
    j = np.arange(128, dtype=float)
    p0 = np.exp(-j/t)
    free = coefficients(j/t, p0/p0.sum(), j[:, None]/s.n, order)[:, 0]
    b = 1/np.expm1(1/t)
    require(abs(free[0]-b/s.n) < 2e-16 and abs(free[1]-b*(1+b)/t/s.n) < 2e-14,
            "free oscillator")
    return subtract(coeff, free)



def thermal(s, temperatures):
    """Exact Gibbs readouts, per-shot noise variance and thermal slopes."""
    q = np.stack([s.probabilities(t) for t in temperatures])
    centered = s.e[None, :]-dot(q, s.e)[:, None]
    slope_q = q*centered/temperatures[:, None]**2
    obs = dot(q, s.values)
    slope = dot(slope_q, s.values)
    bose = 1/np.expm1(1/temperatures)
    data = subtract(obs, bose/s.n)
    slopes = subtract(slope, bose*(1+bose)/(s.n*temperatures**2))
    print("thermal: ensemble trace", s.L, q.shape, flush=True)
    flat = s.reduced.reshape(len(s.e), -1)
    moments = np.zeros((len(q), flat.shape[1]))
    for start in range(0, len(s.e), 512):
        moments += dot(q[:, start:start+512], flat[start:start+512])
    blocks = moments.reshape(len(q), 2, s.L//2, s.L//2)
    rho = np.zeros((len(q), s.L, s.L))
    for p in (0, 1):
        rho[:, p::2, p::2] = blocks[:, p]
    print("thermal: Hermitian checks", s.L, flush=True)
    require(np.max(abs(np.trace(rho, axis1=1, axis2=2)-1)) < 1e-12, "Gibbs normalization")
    require(min(eigvalsh(r, driver="evr")[0] for r in rho) > -1e-12, "Gibbs positivity")
    require(np.max(abs(obs[:, 1]-obs[:, 3]-obs[:, 4])) < 1e-12, "thermal virial identity")
    photons = np.arange(s.L)/s.n
    var_y = dot(np.diagonal(rho, axis1=1, axis2=2), photons**2)-obs[:, 0]**2
    var_u = np.sum(q*centered**2, axis=1)/s.n**2
    require(np.max(abs(s.n*var_u/temperatures**2-slopes[:, 2])) < 1e-10,
            "heat capacity from fluctuations")

    # The fourth moment of either quadrature needs two extra levels.
    a = np.diag(np.sqrt(np.arange(1, s.L+2)), 1)/(2*np.sqrt(s.n))
    means = []
    deviations = []
    for op in (a+a.T, (a-a.T)/1j):
        second = dot(op, op).real
        fourth = dot(second, second)
        x = np.einsum("ijk,jk->i", rho, second[:s.L, :s.L], optimize=False)
        var = np.einsum("ijk,jk->i", rho, fourth[:s.L, :s.L], optimize=False)-x*x
        require(np.all(var > 0), "quadrature noise")
        means.append(x)
        deviations.append(np.sqrt(var))
    require(np.max(abs(means[0]-means[1]-data[:, 1])) < 1e-11, "quadrature readout")
    require(np.max(abs(means[0]+means[1]-data[:, 0]-1/(2*s.n))) < 1e-11, "photon readout")
    # Allocate independent shots between quadrature settings in proportion
    # to the respective standard deviations of the squared quadratures.
    var_z = (deviations[0]+deviations[1])**2
    variance = np.column_stack((var_y, var_z, var_u, var_y, var_u))
    return dict(data=data, slope=slopes, rho=rho, var=variance, force=obs[:, 3], edge=obs[:, 4],
                x_fraction=deviations[0]/(deviations[0]+deviations[1]),
                x2=means[0], p2=means[1], top_two=np.diagonal(rho, axis1=1, axis2=2)[:, -2:].sum(axis=1))


def noise(raw, ids, w, target, common):
    """First-order propagation for independent single-shot and temperature noise."""
    weights2 = np.array(w)**2
    var_m = dot(weights2, sum(raw["var"][i] for i in ids))
    var_t = dot(weights2, sum(raw["slope"][i]**2 for i in ids))
    # For an exactly common offset, the caller evaluates the contrast of
    # thermal slopes as a series instead of subtracting close derivatives.
    sigma_m = np.sqrt(var_m)
    sigma_t = np.sqrt(var_t)
    return dict(points=2*len(w), sigma_shot_times_sqrt_M=sigma_m.tolist(),
                copies_per_point_for_SE_target=((sigma_m/target)**2).tolist(),
                independent_sigma_T_for_SE_target=(target/sigma_t).tolist(),
                common_offset_derivative=common.tolist())


def analyze(s, t, aim_p, aim_q, check=False):
    from scipy.optimize import brentq
    target = np.array([aim_p, aim_p, aim_q, aim_p, aim_q])
    offsets = sorted({0.} | {k*h for h in WINDOWS for k in range(-4, 5)})
    temp = t+np.array(offsets)
    print("analyze: Gibbs weights", s.L, flush=True)
    raw = thermal(s, temp)
    center = offsets.index(0.)
    print("analyze: coefficients", s.L, flush=True)
    coeff = taylor(s, t)
    require(np.max(abs(coeff[0]-raw["data"][center])) < 1e-12, "central Gibbs readout")
    require(np.max(abs(coeff[1]/t-raw["slope"][center])) < 1e-11, "thermal derivative")
    row = dict(levels=s.L, eigenstates=int(s.multiplicity.sum()), distinct_rows=len(s.e),
               virial_error=s.virial_error,
               max_top_two=float(max(raw["top_two"])), max_edge_abs=float(max(abs(raw["edge"]))),
               force=float(raw["force"][center]), edge=float(raw["edge"][center]),
               data=coeff[0].tolist(), slopes=raw["slope"][center].tolist(),
               x2=float(raw["x2"][center]), p2=float(raw["p2"][center]),
               shot_std=np.sqrt(raw["var"][center]).tolist(),
               x_fraction=float(raw["x_fraction"][center]),
               orders_1_3_5=coeff[[1, 3, 5]].tolist())
    h_eq = []
    for i, scale in enumerate(target):
        def objective(h):
            return contrast(coeff, h/t, 0)[i]-scale
        root = brentq(objective, 0., WINDOWS[0], xtol=1e-17)
        h_eq.append(root)
    row["false_match_h"] = h_eq
    row["U_over_Z_smooth"] = float(coeff[1, 2]/coeff[1, 1])
    row["Q_over_P"] = aim_q/aim_p
    row["center_peaks"] = peak_positions(raw["rho"][center], s.n)
    print("analyze: intercepts", s.L, flush=True)
    windows = []
    departures = []
    for h in WINDOWS:
        ids = [[offsets.index(sign*j*h) for j in range(1, 5)] for sign in (1, -1)]
        differences = raw["data"][ids[0]]-raw["data"][ids[1]]
        direct = np.array([dot(weights(k), differences[:k+1]) for k in range(4)])
        fitted = np.array([contrast(coeff, h/t, k) for k in range(4)])
        partial = np.array([contrast(coeff[:12], h/t, k) for k in range(4)])
        departures.append(np.max(abs(fitted-direct)))
        fit = dict(h=h, delta=fitted.tolist(), direct64=direct.tolist(),
                   rel_series_11_to_15=float(np.max(abs(partial/fitted-1))),
                   trace_distance=distance(raw["rho"][ids[0][0]], raw["rho"][ids[1][0]]))
        if h == WINDOWS[2]:
            deriv = coeff[1:]*np.arange(1, len(coeff))[:, None]/t
            fit["noise"] = [noise(raw, [u[:k+1] for u in ids], weights(k), target,
                                  contrast(deriv, h/t, k))
                            for k in range(4)]
        if check and h in (WINDOWS[0], WINDOWS[-1]):
            print("analyze: decimal", s.L, h, flush=True)
            verify = decimal_contrast(s, t, h)
            fit["decimal48"] = verify.tolist()
            fit["max_relative_48"] = float(np.max(abs(fitted/verify-1)))
            require(fit["max_relative_48"] < 2e-8, "independent decimal extrapolation")
        windows.append(fit)
    require(max(departures) < 5e-13, "direct float64 reweighting")
    require(max(w["rel_series_11_to_15"] for w in windows) < 2e-8, "Taylor stability")
    ratios = np.log2(np.abs(np.array(windows[-2]["delta"])/np.array(windows[-1]["delta"])))
    require(np.max(abs(ratios-np.array([1, 3, 3, 5])[:, None])) < .001, "narrow-window powers")
    row.update(max_abs_direct64=float(max(departures)), fitted_powers=ratios.tolist(),
               max_rel_series=float(max(w["rel_series_11_to_15"] for w in windows)))
    if check:
        row.update(windows=windows, offsets=offsets, readouts=raw["data"].tolist())
    return row, raw["rho"]


def run(delta, station, base, driver):
    original = sweep.analyze
    try:
        sweep.analyze = analyze
        result = safe.run(delta, station, base, driver)
    finally:
        sweep.analyze = original
    result["hashes"]["code/src/"+Path(__file__).name] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result["temperature_contraction"] = "einsum optimize=False, batches of 512 eigenstates"
    result["run"] = result["run"].replace("12_safe.py", "12_plain.py")
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--delta", required=True, choices=list(CASES))
    cli.add_argument("--station", required=True, choices=("P", "Q"))
    cli.add_argument("--base", required=True)
    cli.add_argument("--output", required=True, type=Path)
    cli.add_argument("--driver", choices=("evr", "ev"), default="evr")
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.delta, args.station, args.base, args.driver)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write("\n")
    print("Fock check", result["passed"], result["rows"][0]["compare"], flush=True)
    if not result["passed"]:
        raise ArithmeticError("Inspect Fock extrapolation. Result saved.")
