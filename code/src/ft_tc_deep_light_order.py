"""Do smooth finite-ring curves already reproduce both peak rankings?"""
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

ROOT = Path(__file__).resolve().parents[2]
COLUMNS = ("Y", "Z", "U", "Y_free", "U_free")
ORIENTATION = np.array([1., 1., -1., 1., -1.])
SPAN = .0004
RADIUS = .05
FRACTION = .07


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def partition_ceiling(n, g, t, fraction=FRACTION):
    """Upper bound for Z_rel(fraction/T), valid also before Fock projection."""
    z = fraction/t
    return (sum(math.comb(n, j)*math.exp(z*g*g*(n-2*j)**2/n) for j in range(n+1)) /
            (-math.expm1(-z)))


def enclosure(row, cutoff):
    n, g, t = row["N"], row["g"], row["T"]
    center = row[cutoff]
    z = partition_ceiling(n, g, t)
    alpha = RADIUS/(1-RADIUS)
    w = z**(alpha/(1-FRACTION))
    x = SPAN/(t*RADIUS)
    require(2*alpha < 1-FRACTION and w < 2 and x < 1, "complex thermal disk")
    # A standard-deviation bound on the numerator after centering. For Z
    # the sum of two standard deviations bounds that of their difference.
    amplitude = np.array(center["shot_std"])*math.sqrt(w*w-1)/(2-w)
    amplitude[3:] += (1/math.expm1(1/t)+1/math.expm1(1/(t*(1+RADIUS))))/n
    tail = amplitude*x**7/(1-x*x)/SPAN
    c = np.array(center["orders_1_3_5"])
    powers = c*np.array([1/t, SPAN**2/t**3, SPAN**4/t**5])[:, None]
    # For all 0<s<=SPAN, bound deviations of D_A(s)/(2s) from A'(T0).
    deviation = np.abs(powers[1:]).sum(axis=0)+tail
    lo, hi = powers[0]-deviation, powers[0]+deviation
    require(np.all(lo > 0), "positive smooth increments")
    scale = row["P"]/row["Q"]
    ratios = [lo[i]/hi[j]*scale for i, j in ((2, 0), (2, 1), (4, 3), (4, 1))]
    return dict(partition_ceiling=z, power_moment_ceiling=w, max_tail=tail.tolist(),
                terms=powers.tolist(), single_min_ratios=ratios)


def compare(p, q, cutoff):
    a, b = [enclosure(v, cutoff) for v in (p, q)]
    terms = (np.array(a["terms"])-np.array(b["terms"]))*ORIENTATION
    remainder = np.array(a["max_tail"])+np.array(b["max_tail"])
    error = abs(terms[1])+abs(terms[2])+remainder
    require(np.all(np.abs(terms[0]) > error), "unresolved order")
    return dict(P=a, Q=b, signed_leading=terms[0].tolist(), deviation=error.tolist(),
                relative_deviation=(error/abs(terms[0])).tolist(),
                agrees_with_targets=(terms[0] > 0).tolist())


def order_row(p, q):
    require(p["station"] == "P" and q["station"] == "Q", "station")
    require(p["delta"] == q["delta"] and p["N"] == q["N"], "pair settings")
    jump = p["P"]-q["P"]
    heat = q["Q"]-p["Q"]
    target = np.array([jump, jump, heat, jump, heat])
    require(np.all(target > 0), "reference orientation")
    coarse, fine = [compare(p, q, name) for name in ("coarse", "fine")]
    require(coarse["agrees_with_targets"] == fine["agrees_with_targets"], "cutoff dependence")
    contrasts = []
    noise = []
    for a, b in zip(p["fine"]["windows"], q["fine"]["windows"], strict=True):
        require(a["h"] == b["h"], "equal half-step")
        signed = (np.array(a["delta"])-np.array(b["delta"]))*ORIENTATION
        ratio = signed/target
        require((signed[0] > 0).tolist() == fine["agrees_with_targets"], "sampled signs")
        slopes = signed[0]/(2*a["h"])
        require(np.all(abs(slopes-fine["signed_leading"]) <= np.array(fine["deviation"])),
                "observed divided differences outside envelope")
        contrasts.append(dict(h=a["h"], signed_over_target=ratio.tolist()))
        if "noise" in a:
            for i, (v, w) in enumerate(zip(a["noise"], b["noise"], strict=True)):
                sig = np.hypot(v["sigma_shot_times_sqrt_M"], w["sigma_shot_times_sqrt_M"])
                noise.append(dict(degree=i, points_total=2*v["points"], h=a["h"],
                                  M_for_target_order=((sig/target)**2).tolist(),
                                  M_for_smooth_order=((sig/signed[i])**2).tolist()))
    require(len(contrasts) == 13 and len(noise) == 4, "window audit")
    return dict(N=p["N"], delta=p["delta"], P_gap=jump, Q_gap=heat, fine=fine,
                coarse=coarse, contrasts=contrasts, independent_copies_per_point=noise)


def run(inputs):
    pairs = {}
    for path in inputs:
        raw = json.loads(path.read_bytes())
        require(raw["passed"] and raw["J"] == -.2 and raw["omega"] == 1, "input run")
        require(tuple(raw["columns"]) == COLUMNS, "columns")
        for row in raw["rows"]:
            pair = pairs.setdefault((row["delta"], row["N"]), {})
            require(row["station"] not in pair, "duplicate coordinate")
            pair[row["station"]] = row
    results = [order_row(v["P"], v["Q"]) for _, v in sorted(pairs.items())]
    files = [Path(__file__).resolve(), *inputs]
    return dict(base=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                text=True).strip(), hashes={f.relative_to(ROOT).as_posix():
                hashlib.sha256(f.read_bytes()).hexdigest() for f in files}, seed=None,
                python=platform.python_version(), numpy=np.__version__, blas_limit=1,
                passed=True, J=-.2, omega=1, columns=COLUMNS, half_span=SPAN, radius=RADIUS,
                fraction=FRACTION, rows=results,
                ratio_columns=["U_Y", "U_Z", "U_free_Y_free", "U_free_Z"],
                scope="Symmetric raw differences, projected central moments and coefficients. "
                      "P station minus Q for light, reversed for energy. Equal counts per point.",
                run="python code/src/ft_tc_deep_light_order.py --input "+
                    " ".join(f.relative_to(ROOT).as_posix() for f in inputs)+" --output <path>")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input", nargs="+", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run([p.resolve() for p in args.input])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
