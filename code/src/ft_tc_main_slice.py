"""Bounded finite-ring free-energy landscapes for the FT-TC main slice.

H_spin = J sum zz + Delta/2 sum z + h/2 sum x; h=4*g*phi.
Every finite-ring difference uses the SAME N at h=0 and h>0.  The full
translation-sector spectrum is retained.  Mesh refinement diagnoses, but
does not prove, completeness of the search.  This is not an N=infinity solver.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import sys
import time
import traceback


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n",
                         encoding="utf-8")
    temporary.replace(path)


def golden_minimum(function, lo, hi, tolerance):
    """Refine a bracket containing one minimum; no global guarantee."""
    if not (lo < hi and tolerance > 0):
        raise ValueError("require lo<hi and tolerance>0")
    ratio = (math.sqrt(5) - 1) / 2
    c, d = hi - ratio * (hi - lo), lo + ratio * (hi - lo)
    fc, fd = function(c), function(d)
    for _ in range(200):
        if hi - lo <= tolerance:
            x = (lo + hi) / 2
            return {"h": x, "value": function(x), "bracket": [lo, hi]}
        if fc < fd:
            hi, d, fd = d, c, fc
            c = hi - ratio * (hi - lo)
            fc = function(c)
        else:
            lo, c, fc = c, d, fd
            d = lo + ratio * (hi - lo)
            fd = function(d)
    raise RuntimeError("minimum refinement did not converge")


def sampled_minima(function, grid, tolerance):
    """Save both endpoints and refine every sampled interior minimum."""
    if len(grid) < 3 or any(b <= a for a, b in zip(grid, grid[1:])):
        raise ValueError("require a strictly increasing grid with >=3 points")
    values = [function(h) for h in grid]
    if not all(math.isfinite(v) for v in values):
        raise ValueError("nonfinite function value")
    candidates = [{"h": grid[i], "value": values[i], "kind": "endpoint"}
                  for i in (0, len(grid) - 1)]
    # A true minimum can lie inside the first/last cell even when the
    # endpoint is the smallest sampled value (e.g. a nearly saturated spin).
    for i, j in ((0, 1), (len(grid) - 2, len(grid) - 1)):
        endpoint_is_lower = (values[i] <= values[j] if i == 0 else values[j] <= values[i])
        if endpoint_is_lower:
            point = golden_minimum(function, grid[i], grid[j], tolerance)
            if grid[i] + 2*tolerance < point["h"] < grid[j] - 2*tolerance:
                point["kind"] = "interior"
                candidates.append(point)
    for i in range(1, len(grid) - 1):
        if (values[i] <= min(values[i - 1], values[i + 1])
                and values[i] < max(values[i - 1], values[i + 1])):
            point = golden_minimum(function, grid[i - 1], grid[i + 1], tolerance)
            point["kind"] = "interior"
            candidates.append(point)
    return {"grid": grid, "values": values, "candidates": candidates,
            "best": min(candidates, key=lambda p: p["value"])}


def field_grid(config, maximum, level):
    import numpy as np
    linear = np.linspace(0, maximum, config["linear_intervals"] * level + 1)
    small = np.geomspace(config["h_floor"], config["small_h_max"],
                         config["log_intervals"] * level + 1)
    return sorted(set(map(float, linear)) | set(map(float, small)))


def run_case(config, case, N, output_dir, metadata, started):
    from ft_tc_translation_ed import free_energy
    from ft_tc_normal_curvature import normal_curvature
    T, J, Delta, omega = case["T"], config["J"], config["Delta"], config["omega"]
    glocal = normal_curvature(T, J, Delta, omega, 0)["g_local"]
    g_values = [case["g_reference"] + offset for offset in config["g_offsets"]]
    # Equality onset below g_local is covered by this conservative bound.
    # Fixed-g equilibria need only 0<=h<=4*g^2/omega (|<sigma_x>|<=1).
    maximum = max(8 * glocal**2 / omega, 4 * max(g_values)**2 / omega)
    cache = {}
    case_started = time.perf_counter()

    def f(h):
        if h not in cache:
            if len(cache) >= config["max_evaluations_per_case"]:
                raise RuntimeError("pre-registered evaluation limit reached")
            if time.time() - started > config["max_wall_seconds"]:
                raise RuntimeError("pre-registered total wall-time limit reached")
            cache[h] = free_energy(T, J, Delta, h, N)
            if len(cache) % 40 == 0:
                write_json(output_dir / "progress.json", {
                    "status": "running", "T": T, "N": N,
                    "evaluations": len(cache), "last_h": h})
                print(f"T={T:.10g} N={N} evaluations={len(cache)}", flush=True)
        return cache[h]

    f0 = f(0.0)

    def equality(h):
        gain = f0 - f(h)
        if gain <= 0:
            raise RuntimeError("unresolved non-positive transverse-field gain")
        return math.sqrt(omega * h * h / (16 * gain))

    levels = []
    for level in config["grid_levels"]:
        grid = field_grid(config, maximum, level)
        for h in grid:
            f(h)
        equality_grid = [h for h in grid if h >= config["h_floor"]]
        equal_scan = sampled_minima(equality, equality_grid, config["h_tolerance"])
        landscapes = []
        for g, offset in zip(g_values, config["g_offsets"]):
            bound = 4 * g * g / omega
            bounded_grid = sorted(set(h for h in grid if h < bound) | {bound})

            def difference(h):
                return omega * h * h / (16 * g * g) + (f(h) - f0)

            scan = sampled_minima(difference, bounded_grid, config["h_tolerance"])
            for point in scan["candidates"]:
                point["phi"] = point["h"] / (4 * g)
            floor = config["energy_resolution_floor"]
            nonzero = [p for p in scan["candidates"]
                       if p["kind"] == "interior" and p["h"] > config["h_tolerance"]]
            side = min(nonzero, key=lambda p: p["value"]) if nonzero else None
            if side is not None and side["value"] < -floor:
                status = "nonzero_lower"
            elif side is not None and abs(side["value"]) <= floor:
                status = "near_degeneracy_unresolved"
            else:
                status = "normal_lower_on_resolved_scan"
            landscapes.append({"g": g, "offset": offset, "h_bound": bound,
                               "status": status, "best_nonzero": side, **scan})
        levels.append({"level": level, "equal_scan": equal_scan,
                       "landscapes": landscapes})
    payload = {"parameters": {"T": T, "J": J, "Delta": Delta, "omega": omega,
                              "N": N, "g_reference": case["g_reference"]},
               "g_local_infinite": glocal, "f0_same_N": f0,
               "levels": levels, "evaluations": len(cache),
               "spin_free_energy_samples": [{"h": h, "f": v} for h, v in sorted(cache.items())],
               "elapsed_seconds": time.perf_counter() - case_started,
               "provenance": metadata,
               "scope": "finite_ring_ED_in_cavity_variational_potential; not_a_finite_N_phase_transition_or_infinite_chain_proof"}
    write_json(output_dir / f"{case['label']}-N{N}.json", payload)
    return payload


def pilot_gate(config, rows):
    """Check resolved outer flanks and mesh stability before extra temperatures."""
    failures = []
    for row in rows:
        coarse, fine = row["levels"][0], row["levels"][-1]
        for a, b in zip(coarse["landscapes"], fine["landscapes"]):
            if abs(a["best"]["phi"] - b["best"]["phi"]) > config["grid_phi_tolerance"]:
                failures.append(f"grid phi: T={row['parameters']['T']} N={row['parameters']['N']} offset={b['offset']}")
        if fine["landscapes"][0]["status"] != "normal_lower_on_resolved_scan":
            failures.append("negative outer coupling flank not normal")
        if fine["landscapes"][-1]["status"] != "nonzero_lower":
            failures.append("positive outer coupling flank not resolved")
    for label in {r["parameters"]["T"] for r in rows}:
        sizes = sorted((r for r in rows if r["parameters"]["T"] == label),
                       key=lambda r: r["parameters"]["N"])
        a, b = [r["levels"][-1]["landscapes"][-1]["best"]["phi"] for r in sizes]
        if abs(a - b) > config["pilot_size_phi_tolerance"]:
            failures.append(f"outer-flank finite-size drift T={label}")
    return {"passed": not failures, "failures": failures,
            "meaning": "permission_to_extend_diagnostic_grid_only_not_scientific_evidence_upgrade"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--code-version", required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8"))
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = str(config["threads"])
    import numpy as np
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    if (output_dir / "status.json").exists():
        raise FileExistsError("use a new output directory; never overwrite an existing run")
    source_dir = Path(__file__).parent
    metadata = {"code_version": args.code_version, "config_sha256": sha256(args.config),
                "source_sha256": {name: sha256(source_dir / name) for name in (
                    "ft_tc_main_slice.py", "ft_tc_translation_ed.py", "ft_tc_ed.py",
                    "ft_tc_normal_curvature.py")}, "seed": None,
                "python": sys.version, "numpy": np.__version__, "platform": platform.platform(),
                "threads": config["threads"]}
    write_json(output_dir / "config.json", config)
    started = time.time()
    status = {"status": "running", "pid": os.getpid(), "started_unix": started,
              "provenance": metadata, "completed_cases": []}
    write_json(output_dir / "status.json", status)
    try:
        pilot = []
        for i, case in enumerate(config["cases"]):
            for N in config["sizes"]:
                result = run_case(config, case, N, output_dir, metadata, started)
                if i < config["pilot_case_count"]:
                    pilot.append(result)
                status["completed_cases"].append({"label": case["label"], "N": N})
                write_json(output_dir / "status.json", status)
                print(f"completed {case['label']} N={N}", flush=True)
            if i + 1 == config["pilot_case_count"]:
                gate = pilot_gate(config, pilot)
                write_json(output_dir / "pilot-gate.json", gate)
                if not gate["passed"]:
                    raise RuntimeError("pilot acceptance failed; do not expand automatically")
        status.update(status="complete", finished_unix=time.time(), exit_code=0)
        write_json(output_dir / "progress.json", {"status": "complete"})
    except BaseException as exc:
        status.update(status="failed", finished_unix=time.time(), exit_code=1,
                      error=str(exc), traceback=traceback.format_exc())
        raise
    finally:
        write_json(output_dir / "status.json", status)


if __name__ == "__main__":
    main()
