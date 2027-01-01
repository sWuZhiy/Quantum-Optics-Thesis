"""Fixed-coupling Gibbs sweeps and smooth-background controls on periodic rings."""
import argparse
from dataclasses import dataclass
from decimal import Decimal, localcontext
import hashlib
import json
from math import comb
import os
from pathlib import Path
import platform
import subprocess

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from scipy.linalg import eigh

from ft_tc_low_photon import ROOT, J, sectors, distance, require, stats

# Each tuple contains nominal (g, T, P, Q). P and Q are rounded scales only.
CASES = {
    "0.40005": {"P": (.547698617635, .125537250, .000111337535, 1.3298203e-7),
                "Q": (.547680479675, .131438122, .000096153363, 1.6495084e-7)},
    "0.4001": {"P": (.5477100124, .12555214, 8.464125e-5, 1.01134e-7),
               "Q": (.5476954645, .13042090, 7.460876e-5, 1.205116e-7)},
}
CUTS = (24, 30)
NAMES = ("Y", "Z", "U", "Y_free", "U_free")
WINDOWS = tuple(.0004/2**j for j in range(13))
ORDER = 15


@dataclass
class Spectrum:
    n: int
    L: int
    e: np.ndarray
    multiplicity: np.ndarray
    reduced: np.ndarray
    values: np.ndarray
    virial_error: float

    def probabilities(self, t):
        w = self.multiplicity*np.exp(-(self.e-self.e.min())/t)
        return w/w.sum()

    def trace(self, weights):
        """Contract a vector or matrix of diagonal spectral weights."""
        half = self.L//2
        blocks = (weights@self.reduced.reshape(len(self.e), -1))
        blocks = blocks.reshape(*weights.shape[:-1], 2, half, half)
        rho = np.zeros((*weights.shape[:-1], self.L, self.L))
        for p in (0, 1):
            rho[..., p::2, p::2] = blocks[..., p, :, :]
        return rho


def spectrum(n, delta, g, levels):
    """Diagonalize once, retain each eigenstate's spin trace and edge energy."""
    if levels < 4 or levels % 2:
        raise ValueError("use an even number of at least four photon levels")
    sectors_n = sectors(n)
    half = levels//2
    count = sum(sum(x.shape) for _, _, x in sectors_n)*levels
    e = np.zeros(count)
    mult = np.zeros(count, dtype=int)
    reduced = np.zeros((count, 2, half, half))
    # H_int, and the part carried by the last photon link only.
    interaction = np.zeros(count)
    edge = np.zeros(count)
    offset = 0
    for m, basis, x in sectors_n:
        spin = [J*b+delta*z/2 for b, z in basis]
        for parity in (0, 1):
            widths = [x.shape[(j+parity)%2] for j in range(levels)]
            starts = np.cumsum([0]+widths)
            size = int(starts[-1])
            block = slice(offset, offset+size)
            h = np.zeros((size, size), order="F")
            links = []
            for j, width in enumerate(widths):
                i, k = starts[j:j+2]
                s = (j+parity)%2
                h[i:k, i:k] = spin[s]+j*np.eye(width)
                if j:
                    link = g*np.sqrt(j/n)*(x if s == 0 else x.T)
                    h[i:k, starts[j-1]:i] = link
                    links.append(link)
            eigen, v = eigh(h, lower=True, driver="evd", check_finite=False, overwrite_a=True)
            e[block] = eigen
            mult[block] = m
            for p in (0, 1):
                if widths[p] == 0:
                    continue
                # (eigenstate, photon label of fixed parity, spin label).
                u = np.stack([v[starts[j]:starts[j+1]].T for j in range(p, levels, 2)], axis=1)
                reduced[block, p] = u@u.transpose(0, 2, 1)
            for j, link in enumerate(links, 1):
                l, i, k = starts[j-1:j+2]
                contribution = 2*np.einsum("ij,ij->j", v[i:k], link@v[l:i])
                interaction[block] += contribution
                if j == levels-1:
                    edge[block] = contribution
            offset += size
    require(offset == count and mult.sum() == levels*(1 << n), "all energy levels")
    y = np.zeros(count)
    z = np.zeros(count)
    norm = np.zeros(count)
    for p in (0, 1):
        j = np.arange(p, levels, 2)
        diag = np.diagonal(reduced[:, p], axis1=1, axis2=2)
        norm += diag.sum(axis=1)
        y += diag@j/n
        z += np.diagonal(reduced[:, p], offset=1, axis1=1, axis2=2)@np.sqrt(j[1:]*(j[1:]-1))/n
    require(np.max(abs(norm-1)) < 1e-11, "all partial traces")
    force = -interaction/(2*n)
    boundary = levels*edge/(4*n)
    residual = np.max(abs(z-force-boundary))
    require(residual < 1e-10, "Fock-edge virial identity in each eigenstate")
    return Spectrum(n, levels, e, mult, reduced,
                    np.column_stack((y, z, e/n, force, boundary)), float(residual))


def subtract(means, free):
    """Add free-oscillator-subtracted Y and U to Y, Z, U."""
    return np.stack((*means[..., :3].T, means[..., 0]-free, means[..., 2]-free), axis=-1)


def coefficients(gaps, p, values, order):
    """Coefficients in u=(T-T0)/T0 via a normalized Gibbs series."""
    series = np.empty((order+1, values.shape[1]))
    norm = np.empty(order+1)
    before = np.zeros_like(gaps)
    current = p
    for r in range(order+1):
        norm[r] = current.sum()
        series[r] = current@values - norm[1:r+1]@series[:r][::-1]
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


def weights(order):
    """Intercept at zero from equally spaced, positive nodes 1,...,order+1."""
    return [(-1)**(j+1)*comb(order+1, j) for j in range(1, order+2)]


def contrast(series, ratio, degree):
    """Apply the symmetric one-sided extrapolation to the odd Taylor series."""
    w = weights(degree)
    return sum(2*sum(a*j**r for j, a in enumerate(w, 1))*ratio**r*series[r]
               for r in range(1, len(series), 2))


def decimal_contrast(s, t, h):
    """Independent direct endpoint subtraction at 48-digit arithmetic.

    The eigenpairs remain float64. Only propagation and cancellation are
    checked here. All eigenstates are included, even at the narrowest window.
    """
    with localcontext() as ctx:
        ctx.prec = 48
        base = Decimal.from_float(t)
        step = Decimal.from_float(h)
        e0 = Decimal.from_float(float(s.e.min()))
        e = [Decimal.from_float(float(x))-e0 for x in s.e]
        m = [int(x) for x in s.multiplicity]
        obs = [[Decimal.from_float(float(x)) for x in col] for col in s.values[:, :3].T]
        def direct(i):
            temp = base+i*step
            w = [(-x/temp).exp()*k for x, k in zip(e, m)]
            norm = sum(w)
            y, z, u = (sum(a*b for a, b in zip(w, f))/norm for f in obs)
            free = 1/((1/temp).exp()-1)/s.n
            return np.array([y, z, u, y-free, u-free], dtype=object)
        sides = [direct(j)-direct(-j) for j in range(1, 5)]
        return np.array([sum(a*y for a, y in zip(weights(k), sides)) for k in range(4)], float)


def thermal(s, temperatures):
    """Exact Gibbs readouts, per-shot noise variance and thermal slopes."""
    q = np.stack([s.probabilities(t) for t in temperatures])
    centered = s.e[None, :]-(q@s.e)[:, None]
    slope_q = q*centered/temperatures[:, None]**2
    obs = q@s.values
    slope = slope_q@s.values
    bose = 1/np.expm1(1/temperatures)
    data = subtract(obs, bose/s.n)
    slopes = subtract(slope, bose*(1+bose)/(s.n*temperatures**2))
    rho = s.trace(q)
    require(np.max(abs(np.trace(rho, axis1=1, axis2=2)-1)) < 1e-12, "Gibbs normalization")
    require(np.min(np.linalg.eigvalsh(rho)) > -1e-12, "Gibbs positivity")
    require(np.max(abs(obs[:, 1]-obs[:, 3]-obs[:, 4])) < 1e-12, "thermal virial identity")
    photons = np.arange(s.L)/s.n
    var_y = np.diagonal(rho, axis1=1, axis2=2)@photons**2-obs[:, 0]**2
    var_u = np.sum(q*centered**2, axis=1)/s.n**2
    require(np.max(abs(s.n*var_u/temperatures**2-slopes[:, 2])) < 1e-10,
            "heat capacity from fluctuations")

    # The fourth moment of either quadrature needs two extra levels.
    a = np.diag(np.sqrt(np.arange(1, s.L+2)), 1)/(2*np.sqrt(s.n))
    means = []
    deviations = []
    for op in (a+a.T, (a-a.T)/1j):
        second = (op@op).real
        fourth = second@second
        x = np.einsum("ijk,jk->i", rho, second[:s.L, :s.L])
        var = np.einsum("ijk,jk->i", rho, fourth[:s.L, :s.L])-x*x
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
    var_m = weights2@sum(raw["var"][i] for i in ids)
    var_t = weights2@sum(raw["slope"][i]**2 for i in ids)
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
    raw = thermal(s, temp)
    center = offsets.index(0.)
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
    row["center_peaks"] = stats(raw["rho"][center], s.n)["peak_locations_nonnegative"]
    windows = []
    departures = []
    for h in WINDOWS:
        ids = [[offsets.index(sign*j*h) for j in range(1, 5)] for sign in (1, -1)]
        differences = raw["data"][ids[0]]-raw["data"][ids[1]]
        direct = np.array([weights(k)@differences[:k+1] for k in range(4)])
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


def compute(n, delta, name, settings):
    g, t, p, q = settings
    history = []
    for levels in CUTS:
        s = spectrum(n, float(delta), g, levels)
        row, rho = analyze(s, t, p, q, levels == CUTS[-1])
        if history:
            base = history[-1]
            diffs = [distance(a, b) for a, b in zip(previous, rho)]
            compare = dict(max_trace_distance=max(diffs), samples=len(diffs))
            for key in ("data", "slopes", "orders_1_3_5", "false_match_h"):
                ratio = np.array(base[key])/np.array(row[key])
                compare["max_relative_"+key] = float(np.max(abs(ratio-1)))
            require(max(diffs) < 1e-7 and row["max_top_two"] < 1e-15, "Fock convergence")
            require(compare["max_relative_orders_1_3_5"] < 1e-5, "Fock response stability")
        history.append(row)
        previous = rho
        del s
    return dict(delta=delta, station=name, N=n, g=g, T=t, P=p, Q=q, compare=compare,
                coarse=history[0], fine=history[-1])


def run():
    rows = []
    for delta, stations in CASES.items():
        for name, settings in stations.items():
            for n in (4, 6, 8, 10):
                row = compute(n, delta, name, settings)
                rows.append(row)
                print(delta, name, n, row["fine"]["slopes"], row["compare"], flush=True)
    origin = Path(__file__).resolve()
    sources = (origin, origin.with_name("ft_tc_low_photon.py"))
    return dict(base=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                text=True).strip(), hashes={p.relative_to(ROOT).as_posix():
                hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
                seed=None, python=platform.python_version(), numpy=np.__version__,
                scipy=scipy.__version__, blas_limit=1, passed=True, J=J, omega=1, rows=rows,
                columns=NAMES, order=ORDER, degrees=[0, 1, 2, 3], noise_h=WINDOWS[2],
                scope="Nominal settings, fixed g, independent copies. Free denotes subtracted."
                      " Each finite ring is smooth. P and Q are reference scales only.",
                run="python code/src/ft_tc_deep_light.py --output <path>")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
