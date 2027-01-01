"""Check joint energy and field contrasts, including a controlled step response."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import subprocess

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from scipy.optimize import brentq

from ft_tc_deep_light import NAMES, ROOT, weights
from ft_tc_low_photon import J, require

HALF_SPAN = .0004


def slope_bounds(row, result, span=HALF_SPAN):
    """Conditional continuous-interval bounds from central projected variances."""
    n = row["N"]
    g = row["g"]
    t = row["T"]
    dim = result["levels"]
    # Width of the finite, projected Hamiltonian by the triangle inequality.
    width = dim-1 + 2*n*(abs(J)+abs(float(row["delta"]))/2)+4*abs(g)*math.sqrt(n*(dim-1))
    eta = width*(1/(t-span)-1/t)
    sy, sz, su = result["shot_std"][:3]
    # Upper bounds on |dY/dU| and |dZ/dU|. The common weight normalization
    # cancels between the two variances.
    cy = math.exp(eta/2)*sy/su
    cz = math.exp(eta/2)*sz/su
    heat_floor = math.exp(-eta)*n*su**2/(t+span)**2
    bose = 1/math.expm1(1/(t+span))
    fraction = bose*(1+bose)/(n*(t-span)**2*heat_floor)
    require(0 < fraction < 1, "free heat capacity versus lower bound")
    r = row["P"]/row["Q"]
    bounds = dict(U_Y=r/cy, U_Z=r/cz, U_free_Y_free=r*(1-fraction)/(cy+fraction),
                  U_free_Z=r*(1-fraction)/cz)
    return dict(width_bound=width, max_log_weight_ratio=eta, heat_floor=heat_floor,
                max_free_fraction=fraction, min_scaled_ratios=bounds,
                simultaneous_floor={k:(v-1)/(v+1) for k, v in bounds.items()})


def response(j, sigma, offset=0.):
    """Hot-minus-cold fraction of an ideal Gaussian-broadened unit step."""
    if sigma == 0:
        return (math.copysign(1., j+offset) if j+offset else 0.)/2 + (
                math.copysign(1., j-offset) if j-offset else 0.)/2
    if sigma < 0:
        raise ValueError("nonnegative width")
    scale = math.sqrt(2)*sigma
    return (math.erf((j+offset)/scale)+math.erf((j-offset)/scale))/2


def transfer(w, sigma_over_h, offset_over_h=0.):
    return sum(v*response(j, sigma_over_h, offset_over_h) for j, v in enumerate(w, 1))


def efficiency(i, j, sigma):
    """Step amplitude per signed weight norm with the linear slope removed."""
    return (j*response(i, sigma)-i*response(j, sigma))/(i+j)


def continuous(sigma_over_span):
    """Optimal relative inner position with the outer position set to one."""
    if sigma_over_span <= 0:
        raise ValueError("positive Gaussian width")
    s = sigma_over_span
    def condition(x):
        derivative = math.sqrt(2/math.pi)*math.exp(-.5*(x/s)**2)/s
        return (1+x)*derivative-response(x, s)-response(1., s)
    x = brentq(condition, 0., 1., xtol=1e-14)
    return dict(sigma_over_span=s, inner_fraction=x, fraction_shots_inner=1/(1+x),
                efficiency=efficiency(x, 1., s))


def control():
    # Roots bracket the first sign change; the proof of uniqueness uses
    # the polynomial in exp(-h^2/(2 sigma^2)) for the derivative.
    flips = {str(k):brentq(lambda r:transfer(weights(k), r), .1, 8.) for k in (2, 3)}
    switch = brentq(lambda r:efficiency(1, 4, r)-efficiency(2, 4, r), .1, 8.)
    samples = []
    for s in (0., .1, .25, .5, .75, 1., 1.25, 1.5, 2., 3., 4., 8.):
        values = [(efficiency(i, j, s), i, j) for i in range(1, 4) for j in range(i+1, 5)]
        value, inner, outer = max(values)
        require((inner, outer) == (1 if s < switch else 2, 4), "global discrete design")
        row = dict(sigma_over_h=s, symmetric_polynomial=[transfer(weights(k), s) for k in range(4)],
                   pair_14=transfer([4/3, 0, 0, -1/3], s),
                   pair_24=transfer([0, 2, 0, -1], s), best_pair=[inner, outer],
                   best_grid_efficiency=value)
        if s:
            ideal = continuous(s/4)
            require(ideal["efficiency"] >= value-1e-14, "continuous versus grid")
            row["continuous"] = ideal
        samples.append(row)
    return dict(sign_reversal_sigma_over_h=flips, pair_switch_sigma_over_h=switch, grid=samples)


def joint(row):
    coarse = slope_bounds(row, row["coarse"])
    fine = slope_bounds(row, row["fine"])
    p, q = row["P"], row["Q"]
    table = row["fine"]["windows"]
    raw = np.array([w["delta"][0] for w in table])
    require(np.all(raw > 0), "positive sampled smooth contrasts")
    empirical = {}
    for key, (a, b) in dict(U_Y=(2, 0), U_Z=(2, 1), U_free_Y_free=(4, 3), U_free_Z=(4, 1)).items():
        values = raw[:, a]/raw[:, b]*p/q
        require(1 < fine["min_scaled_ratios"][key] < min(values), "conditional separation")
        empirical[key] = [float(min(values)), float(max(values))]
    lookup = {w["h"]:np.array(w["delta"]) for w in table}
    # Outer 4h fixed at HALF_SPAN. Write both filters as exact linear
    # combinations of stable degree-one contrasts.
    h = HALF_SPAN/4
    pair14 = (2*lookup[h][1]+lookup[2*h][1])/3
    pair24 = lookup[2*h][1]
    require(np.max(abs(pair14-(4*lookup[h][0]-lookup[4*h][0])/3)) < 1e-15, "pair identity")
    target = np.array([p, p, q, p, q])
    return dict(N=row["N"], delta=row["delta"], station=row["station"], coarse=coarse,
                fine=fine, observed_scaled_ratios=empirical,
                pair14_over_target=(pair14/target).tolist(),
                pair24_over_target=(pair24/target).tolist(),
                smooth_bias_ratio_abs=np.abs(pair14/pair24).tolist())


def run(inputs):
    rows = []
    for path in inputs:
        source = json.loads(path.read_bytes())
        require(source["passed"] and source["J"] == J and source["omega"] == 1, "source status")
        require(tuple(source["columns"]) == NAMES, "inputs")
        rows.extend(joint(row) for row in source["rows"])
    require(len({(r["delta"], r["station"], r["N"]) for r in rows}) == len(rows), "duplicate row")
    code = Path(__file__).resolve()
    files = (code, code.with_name("ft_tc_deep_light.py"), code.with_name("ft_tc_low_photon.py"), *inputs)
    return dict(base=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                text=True).strip(), hashes={p.relative_to(ROOT).as_posix():
                hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
                seed=None, python=platform.python_version(), numpy=np.__version__,
                scipy=scipy.__version__, blas_limit=1, passed=True, J=J, omega=1,
                rows=rows, columns=NAMES, half_span=HALF_SPAN, step_control=control(),
                scope="Conditional finite-Fock inequalities. Centered Gaussian step and equal-noise "
                      "design are separate model checks, not inferred experimental properties.",
                run="python code/src/ft_tc_deep_light_joint.py --input "+
                    " ".join(p.relative_to(ROOT).as_posix() for p in inputs)+" --output <path>")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input", nargs="+", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data = run([p.resolve() for p in args.input])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(data, out, indent=2, allow_nan=False)
        out.write("\n")
