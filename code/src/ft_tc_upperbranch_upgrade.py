"""Upgrade the FT-TC upper-branch representative slices on a large-RAM host.

For each input slice this driver repeats the two temperatures with the
production global-stationary settings (ED N=10 scan, ED N=12 refinement,
NLCE and transfer-matrix cross-checks).  At the lower-temperature finite-field
minimum it additionally evaluates periodic ED at N=14.  The N=14 value is a
targeted finite-size diagnostic, not an N=14 refinement or a thermodynamic-
limit proof.

One checkpoint JSON is written per Delta, so a completed production search is
not lost if the later N=14 diagonalization is interrupted.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import time
import traceback


GIB = 1024 ** 3


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def configure_threads(threads: int) -> dict:
    if threads < 1:
        raise ValueError("threads must be positive")
    settings = {
        "OPENBLAS_NUM_THREADS": str(threads),
        "OMP_NUM_THREADS": str(threads),
        "MKL_NUM_THREADS": str(threads),
        "NUMEXPR_NUM_THREADS": str(threads),
    }
    for key, value in settings.items():
        os.environ[key] = value
    return settings


def slice_from_payload(payload: dict, source: Path) -> dict:
    parameters = payload["parameters"]
    temperatures = [float(value) for value in parameters["T"]]
    if len(temperatures) != 2 or temperatures[0] >= temperatures[1]:
        raise ValueError(f"{source}: expected two increasing temperatures")
    return {
        "source": source,
        "T": temperatures,
        "J": float(parameters["J"]),
        "Delta": float(parameters["Delta"]),
        "omega": float(parameters["omega"]),
    }


def stable_delta_label(delta: float) -> str:
    return f"{delta:.8g}".replace(".", "p")


def n14_summary(g_local: float, minimum: dict, g_n14: float) -> dict:
    ed_n12 = float(minimum["g_equal"])
    nlce = float(minimum["nlce"]["g_equal_aitken"])
    transfer = float(minimum["transfer"]["extrap_last3"])
    depth = g_local - g_n14
    method_scale = max(abs(nlce - ed_n12), abs(transfer - ed_n12))
    return {
        "g_equal": g_n14,
        "g_equal_minus_g_local": g_n14 - g_local,
        "depth_below_g_local": depth,
        "N14_minus_N12": g_n14 - ed_n12,
        "N14_minus_NLCE_Aitken": g_n14 - nlce,
        "N14_minus_transfer_last3": g_n14 - transfer,
        "signal_to_N14_N12_change": (
            None if g_n14 == ed_n12 else depth / abs(g_n14 - ed_n12)
        ),
        "signal_to_existing_cross_method_scale": (
            None if method_scale == 0.0 else depth / method_scale
        ),
    }


def run_slice(case: dict, output_path: Path, progress_path: Path,
              thread_settings: dict, min_available_gib: float,
              overwrite: bool) -> dict:
    from ft_tc_32gb_reentrant_ed import (
        dense_ed_memory_estimate,
        peak_process_memory_bytes,
        physical_memory,
    )
    from ft_tc_ed import free_energy as periodic_free_energy
    from ft_tc_global_stationary import analyze
    from ft_tc_thermal_threshold import equal_coupling

    if output_path.exists() and not overwrite:
        payload = json.loads(output_path.read_text(encoding="utf-8"))
        if payload.get("status") == "complete":
            print(f"skip complete {output_path}", flush=True)
            return payload
        if payload.get("status") != "full_analysis_complete":
            raise RuntimeError(f"inspect incomplete checkpoint: {output_path}")
        values = payload["values"]
        full_elapsed = float(payload["runtime"]["full_analysis_seconds"])
        print(f"resume N=14 stage for Delta={case['Delta']:.8g}", flush=True)
    else:
        started = time.perf_counter()
        scan = {"N": 10, "h_min": 0.005, "points": 200}
        refine = {"N": 12, "tol": 1e-4}
        crosscheck = {"orders": [10, 11, 12], "Ms": [12, 16, 18, 20]}
        print(f"Delta={case['Delta']:.8g}: production two-temperature search",
              flush=True)
        values = [
            analyze(T, case["J"], case["Delta"], case["omega"],
                    scan, refine, crosscheck)
            for T in case["T"]
        ]
        full_elapsed = time.perf_counter() - started
        source_dir = Path(__file__).parent
        payload = {
            "status": "full_analysis_complete",
            "model": "FT_TC_equilibrium_effective_model",
            "units": "hbar=kB=1",
            "parameters": {
                "T": case["T"], "J": case["J"],
                "Delta": case["Delta"], "omega": case["omega"],
                "scan": scan, "refine": refine,
                "crosscheck": crosscheck,
                "N14_evaluation": "at_N12_refined_lower_temperature_minimum",
                "seed": None,
            },
            "values": values,
            "runtime": {
                "full_analysis_seconds": full_elapsed,
                "python": sys.version,
                "platform": platform.platform(),
                "thread_environment": thread_settings,
            },
            "sources_sha256": {
                "input_json": _sha256(case["source"]),
                "ft_tc_upperbranch_upgrade.py": _sha256(Path(__file__)),
                **{
                    name: _sha256(source_dir / name)
                    for name in [
                        "ft_tc_32gb_reentrant_ed.py", "ft_tc_ed.py",
                        "ft_tc_global_stationary.py", "ft_tc_nlce.py",
                        "ft_tc_normal_curvature.py",
                        "ft_tc_thermal_threshold.py", "ft_tc_transfer.py",
                    ]
                },
            },
        }
        _write_json(output_path, payload)
        _write_json(progress_path, {
            "status": "running", "Delta": case["Delta"],
            "stage": "full_analysis_complete", "output": str(output_path),
        })
        print(f"checkpointed full analysis in {full_elapsed:.1f} s", flush=True)

    lower = values[0]
    if len(lower["minima"]) != 1:
        raise RuntimeError("lower-temperature slice must have one minimum")
    minimum = lower["minima"][0]
    h_star = float(minimum["h_star"])
    estimate = dense_ed_memory_estimate(14)
    memory = physical_memory()
    required = max(min_available_gib, 1.25 * estimate["estimated_peak_gib"])
    if memory.get("available") and memory["available_gib"] < required:
        raise MemoryError(
            f"only {memory['available_gib']:.2f} GiB available; "
            f"require {required:.2f} GiB")

    print(f"Delta={case['Delta']:.8g}: targeted N=14 at h={h_star:.12g}",
          flush=True)
    started = time.perf_counter()
    f0 = periodic_free_energy(
        lower["T"], case["J"], case["Delta"], 0.0, 14)
    fh = periodic_free_energy(
        lower["T"], case["J"], case["Delta"], h_star, 14)
    g_n14 = equal_coupling(case["omega"], h_star, f0, fh)
    if g_n14 is None:
        raise RuntimeError("N=14 finite-field free-energy gain is non-positive")
    n14_elapsed = time.perf_counter() - started
    payload["N14_targeted_check"] = {
        "T": lower["T"], "h": h_star, "N": 14,
        "f_normal_per_site": f0, "f_finite_field_per_site": fh,
        "comparison": n14_summary(lower["g_local"], minimum, g_n14),
        "scope": "fixed_h_evaluation_not_N14_minimum_refinement",
        "memory_preflight": {
            **estimate, "required_available_gib": required,
            "physical_memory_before_case": memory,
        },
    }
    payload["runtime"]["N14_seconds"] = n14_elapsed
    payload["runtime"]["total_seconds"] = full_elapsed + n14_elapsed
    peak = peak_process_memory_bytes()
    payload["runtime"]["peak_process_memory_bytes"] = peak
    payload["runtime"]["peak_process_memory_gib"] = (
        None if peak is None else peak / GIB)
    payload["status"] = "complete"
    _write_json(output_path, payload)
    _write_json(progress_path, {
        "status": "running", "Delta": case["Delta"],
        "stage": "slice_complete", "output": str(output_path),
    })
    print(f"completed {output_path} in {payload['runtime']['total_seconds']:.1f} s",
          flush=True)
    return payload


def main() -> None:
    project_root = Path(__file__).resolve().parents[2]
    input_dir = project_root / "results/runs/2026-11-23-ft-tc-upperbranch"
    default_output = project_root / "results/runs/2026-12-15-ft-tc-upperbranch-upgrade"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, nargs="+", default=[
        input_dir / "upper-D03.json", input_dir / "upper-D038.json"])
    parser.add_argument("--output-dir", type=Path, default=default_output)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--min-available-gib", type=float, default=20.0)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    if args.min_available_gib < 0:
        parser.error("min-available-gib must be non-negative")
    thread_settings = configure_threads(args.threads)
    output_dir = args.output_dir.resolve()
    status_path = output_dir / "status.json"
    progress_path = output_dir / "progress.json"
    started = time.time()
    _write_json(status_path, {
        "status": "running", "started_unix": started,
        "pid": os.getpid(), "inputs": [str(path.resolve()) for path in args.input],
    })
    try:
        cases = []
        for path in args.input:
            source = path.resolve()
            cases.append(slice_from_payload(
                json.loads(source.read_text(encoding="utf-8")), source))
        outputs = []
        for index, case in enumerate(cases, start=1):
            _write_json(progress_path, {
                "status": "running", "completed_slices": index - 1,
                "total_slices": len(cases), "Delta": case["Delta"],
                "stage": "starting_slice",
            })
            name = f"upper-D{stable_delta_label(case['Delta'])}-full-n14.json"
            outputs.append(str((output_dir / name).resolve()))
            run_slice(case, output_dir / name, progress_path,
                      thread_settings, args.min_available_gib, args.overwrite)
        _write_json(progress_path, {
            "status": "complete", "completed_slices": len(cases),
            "total_slices": len(cases), "outputs": outputs,
        })
        _write_json(status_path, {
            "status": "complete", "started_unix": started,
            "finished_unix": time.time(), "pid": os.getpid(),
            "outputs": outputs,
        })
    except BaseException as exc:
        _write_json(status_path, {
            "status": "failed", "started_unix": started,
            "finished_unix": time.time(), "pid": os.getpid(),
            "error": f"{type(exc).__name__}: {exc}",
            "traceback": traceback.format_exc(),
        })
        raise


if __name__ == "__main__":
    main()
