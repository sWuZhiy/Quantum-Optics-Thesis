"""Field search for the spatially infinite FT-TC chain at finite T.

H_s=J sum zz + Delta/2 sum z + h/2 sum x (Pauli, kB=hbar=1).
At each M subtract the matched normal state before extrapolating in 1/M^2.
Field meshes and method differences provide empirical diagnostics only.
"""
import argparse
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import time

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from ft_tc_main_slice import field_grid, sampled_minima, sha256, write_json
from ft_tc_main_slice_report import verify_provenance
from ft_tc_nlce import open_total_free_energy
from ft_tc_normal_curvature import normal_curvature
from ft_tc_sextic_infinite import infinite_coefficients
from ft_tc_thermal_threshold import aitken_last_three
from ft_tc_transfer import classical_chain, free_energy, independent_spin


def tfim(T, J, h, n=4096):
    """Delta=0. Integral over k of -T ln[2 cosh(epsilon_k/(2T))]."""
    k = np.pi * (np.arange(n) + .5) / n
    x = np.hypot(J * np.sin(k), h / 2 + J * np.cos(k)) / T
    return -T * float(np.mean(np.logaddexp(x, -x)))


def weights(M, degree):
    """Linear weights for the polynomial intercept, using scaled abscissae."""
    if len(set(M)) != len(M) or not 0 <= degree < len(M) or min(M) < 2:
        raise ValueError("invalid Trotter window")
    x = (min(M) / np.asarray(M, dtype=float))**2
    design = np.vander(x, degree + 1, increasing=True)
    return dict(zip(M, np.linalg.pinv(design)[0].tolist()))


class Chain:
    def __init__(self, cfg, T, J, delta, deadline):
        self.cfg = cfg
        self.params = T, J, delta
        self.deadline = deadline
        self.fit = {k: weights(**w) for k, w in cfg["windows"].items()}
        self.zero = classical_chain(T, J, delta)
        self.cache = {}

    def raw(self, h, M):
        if h not in self.cache:
            if len(self.cache) >= self.cfg["max_fields_per_T"]:
                raise RuntimeError("field evaluation budget exhausted")
            self.cache[h] = {}
        row = self.cache[h]
        if M not in row:
            if time.monotonic() > self.deadline:
                raise TimeoutError("wall-time budget exhausted")
            r = free_energy(*self.params, h, M, tol=self.cfg["perron_tol"])
            if not r["converged"] or not math.isfinite(r["f"]):
                raise ArithmeticError("invalid Perron estimate")
            if h == 0 and abs(r["f"] - self.zero) > self.cfg["normal_abs_tol"]:
                raise ArithmeticError("failed classical-chain check")
            row[M] = [r["f"], r["iterations"], r["residual"]]
        return row[M][0]

    def delta_f(self, h, window):
        return math.fsum(w * (self.raw(h, M) - self.raw(0., M))
                         for M, w in self.fit[window].items())

    def export(self):
        return {"params": self.params, "exact_f0": self.zero, "weights": self.fit,
                "normal_errors": {m: row[0] - self.zero for m, row in self.cache[0].items()},
                "columns": ["h", "M", "f", "iterations", "residual"],
                "rows": [[h, m, *v] for h, ms in sorted(self.cache.items())
                         for m, v in sorted(ms.items())]}


def calibrate(cfg, T, deadline):
    rows = []
    for J, delta in [(0., cfg["Delta"]), (cfg["J"], 0.)]:
        chain = Chain(cfg, T, J, delta, deadline)

        def exact(h):
            return float(independent_spin(T, delta, h)) if J == 0 else tfim(T, J, h)

        for h, tol in zip(cfg["calibration_fields"], cfg["calibration_abs_tol"], strict=True):
            ref = exact(h) - exact(0.)
            error = chain.delta_f(h, "main") - ref
            if abs(error) > tol:
                raise ArithmeticError(f"failed calibration {T=} {J=} {h=} {error=}")
            rows.append(dict(T=T, J=J, Delta=delta, h=h, exact=ref, error=error, tol=tol))
        rows.append(chain.export())
    return rows


def g_equal(h, df, omega):
    if h <= 0 or df >= 0:
        raise ValueError("equality requires h>0 and a positive gain")
    return math.sqrt(-omega * h*h / (16 * df))


def nonzero(scan, floor):
    return min((c for c in scan["candidates"] if c["kind"] == "interior"
                and c["h"] >= floor), key=lambda c: c["value"], default=None)


def retain_grid_minimum(record):
    """Never discard a lower sampled value in a noisy refinement.

    A grid observation is not an independently refined stationary point.
    Keep all original candidates for comparison and branch diagnostics.
    """
    value,h = min(zip(record["values"],record["grid"],strict=True))
    old = record["best"]
    if value >= old["value"]:
        return None
    sample = {"h":h, "value":value, "kind":"sample"}
    if "g" in record:
        sample["phi"] = h/(4*record["g"])
    record["candidates"].append(sample)
    record["best"] = sample
    return {"before":old, "after":sample}


def search(cfg, case, chain, glocal):
    """Use a common set of g values for the independent field optimizations."""
    omega, floor = cfg["omega"], cfg["h_floor"]
    scans = {}
    for spec in cfg["scans"]:
        window, tol = spec["window"], spec["h_tol"]
        grid = field_grid(cfg, 8 * glocal**2 / omega, spec["level"])
        # Near a sextic onset D is tiny. Dividing a noisy gain by h^2 can
        # produce spurious equal-coupling minima. Keep the full grid for D.
        eq_floor = case.get("equality_floor", floor)
        extra = [eq_floor, *case.get("sextic_fields", [])]
        if min(extra) <= 0 or max(extra) >= grid[-1] or eq_floor < floor:
            raise ValueError("invalid additional field or equality floor")
        grid = sorted(set(grid).union(extra))

        def equality(h):
            return g_equal(h, chain.delta_f(h, window), omega)

        eq = sampled_minima(equality, [h for h in grid if h >= eq_floor], tol)
        retain_grid_minimum(eq)
        scans[spec["name"]] = {"grid": grid, "equal": eq,
                               "onset": min(glocal, eq["best"]["value"]), "fixed_g": []}

    center = scans["fine"]["onset"] if case["center"] == "onset" else glocal
    for spec in cfg["scans"]:
        scan = scans[spec["name"]]
        for offset in case["offsets"]:
            g = center + offset
            upper = 4*g*g / omega
            grid = [h for h in scan["grid"] if h < upper] + [upper]

            def D(h):
                return omega*h*h/(16*g*g) + chain.delta_f(h, spec["window"])

            landscape = sampled_minima(D, grid, spec["h_tol"])
            for pt in landscape["candidates"]:
                pt["phi"] = pt["h"]/(4*g)
            landscape.update(g=g, offset=offset, upper=upper,
                             branch=nonzero(landscape, floor))
            retain_grid_minimum(landscape)
            scan["fixed_g"].append(landscape)
        print(f"T={case['T']} {spec['name']} fields={len(chain.cache)}", flush=True)
    return center, scans


def accelerate(totals):
    seq = [b-a for a, b in zip(totals, totals[1:])]
    a, b = aitken_last_three(seq[:-1]), aitken_last_three(seq)
    if a is None or b is None:
        raise ArithmeticError("unresolved NLCE acceleration denominator")
    return {"F": totals, "raw": seq, "previous": a, "last": b}


def nlce(chain, h):
    totals = []
    for L in chain.cfg["nlce_lengths"]:
        if time.monotonic() > chain.deadline:
            raise TimeoutError("wall-time budget exhausted")
        totals.append(open_total_free_energy(*chain.params, h, L))
    return accelerate(totals)


def check_field(chain, h, normal):
    matter = nlce(chain, h)
    values = {k: chain.delta_f(h, k) for k in chain.fit}
    for key in ("previous", "last"):
        values[key] = matter[key] - normal[key]
    return {"h": h, "nlce": matter, "df": values,
            "raw_nlce_df": [a-b for a, b in zip(matter["raw"], normal["raw"])]}


def diagnostics(cfg, values, drift, floor):
    differences = {"short": abs(values["short"]-values["main"]),
                   "large": abs(values["large"]-values["main"]),
                   "nlce": abs(values["last"]-values["main"]),
                   "nlce_window": abs(values["last"]-values["previous"]),
                   "optimization": drift}
    resolution = max(floor, *differences.values())
    ratio = abs(values["main"])/resolution if resolution > 0 else None
    same = all(v * values["main"] > 0 for v in values.values())
    return {"values": values, "differences": differences, "resolution": resolution,
            "ratio": ratio, "resolved": same and ratio is not None and ratio >= cfg["min_ratio"]}


def run_case(cfg, case, deadline):
    T, omega = case["T"], cfg["omega"]
    chain = Chain(cfg, T, cfg["J"], cfg["Delta"], deadline)
    glocal = normal_curvature(*chain.params, omega, 0.)["g_local"]
    coeff = infinite_coefficients(*chain.params)
    if abs(coeff["a2"] + omega/(16*glocal**2)) > cfg["normal_abs_tol"]:
        raise ArithmeticError("inconsistent normal response")
    center, scans = search(cfg, case, chain, glocal)
    normal = nlce(chain, 0.)
    probes = []
    for i, offset in enumerate(case["offsets"]):
        if offset not in case["probes"]:
            continue
        tracks = {name: scan["fixed_g"][i]["branch"] for name, scan in scans.items()}
        if any(pt is None for pt in tracks.values()):
            probes.append({"offset": offset, "unresolved": "missing branch", "tracks": tracks})
            continue
        h, value = tracks["fine"]["h"], tracks["fine"]["value"]
        check = check_field(chain, h, normal)
        cost = omega*h*h / (16*(center+offset)**2)
        drift = max(abs(pt["value"] - value) for pt in tracks.values())
        check.update(offset=offset, tracks=tracks,
                     D=diagnostics(cfg, {k: cost + v for k, v in check["df"].items()},
                                   drift, cfg["diagnostic_floor_D"]))
        probes.append(check)
        print(f"T={T} {offset=:+.6g} h={h:.8g} D={value:.6g}", flush=True)

    onset_check = None
    eq = scans["fine"]["equal"]["best"]
    if eq["kind"] == "interior" and eq["value"] < glocal:
        h = eq["h"]
        data = check_field(chain, h, normal)
        depths = {k: glocal - g_equal(h, df, omega) for k, df in data["df"].items()}
        drift = max(abs(s["onset"] - scans["fine"]["onset"]) for s in scans.values())
        floor = 8 * eq["value"]**3 * cfg["diagnostic_floor_D"] / (omega*h*h)
        onset_check = dict(data, depth=diagnostics(cfg, depths, drift, floor))

    extra = [check_field(chain, h, normal) for h in cfg["extra_probe_h"]]
    if time.monotonic() > deadline:
        raise TimeoutError("wall-time budget exhausted")
    return {"T": T, "g_local": glocal, "center": center, "coefficients": coeff,
            "scans": scans, "probes": probes, "onset_check": onset_check, "extra": extra,
            "normal_nlce": normal, "normal_nlce_error": normal["last"] - chain.zero,
            "transfer": chain.export()}


def main():
    src = Path(__file__).resolve().parent
    root = src.parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    cfg = json.loads(args.config.read_text(encoding="utf-8-sig"))
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    names = ["transfer_slice", "main_slice", "main_slice_report", "nlce", "normal_curvature",
             "sextic_infinite", "landau_paths", "thermal_threshold", "ed", "transfer"]
    meta = {"code_version": subprocess.check_output(["git", "rev-parse", "HEAD"],
                                                    cwd=root, text=True).strip(),
            "config_name": args.config.name, "config_sha256": sha256(args.config),
            "seed": None, "threads": 1,
            "source_sha256": {p.name: sha256(p) for p in (src/f"ft_tc_{n}.py" for n in names)},
            "python": platform.python_version(), "numpy": np.__version__}
    status = {"provenance": meta, "config": cfg, "sha256": {}, "status": "running"}
    deadline = start + cfg["max_wall_seconds"]
    try:
        status["audit"] = verify_provenance(meta, root, args.config.name)["status"]
        write_json(out/"status.json", status)
        calibration = [calibrate(cfg, case["T"], deadline) for case in cfg["cases"]]
        write_json(out/"calibration.json", calibration)
        status["sha256"]["calibration.json"] = sha256(out/"calibration.json")
        print("Calibration passed", flush=True)
        for case in cfg["cases"]:
            data = run_case(cfg, case, deadline)
            filename = f"T{case['T']:.6f}.json"
            (out/filename).write_text(json.dumps(data, separators=(",", ":"), allow_nan=False)
                                      + "\n", encoding="utf-8")
            status["sha256"][filename] = sha256(out/filename)
            write_json(out/"status.json", status)
        status["status"] = "complete"
    except Exception as exc:
        status.update(status="failed", error=repr(exc))
        raise
    finally:
        status["elapsed_seconds"] = time.monotonic() - start
        write_json(out/"status.json", status)


if __name__ == "__main__":
    main()
