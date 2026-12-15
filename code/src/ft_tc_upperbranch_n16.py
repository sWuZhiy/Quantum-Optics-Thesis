"""Run exact translation-sector checks for FT-TC upper-branch minima.

Inputs are the audited N=12/N=14 upper-branch upgrade records.  For each slice
the code evaluates a complete finite-ring spectrum at the fixed N=12
minimum position.  Translation sectors reduce memory without changing the
Hamiltonian or discarding eigenvalues.  This is still a fixed-h finite-size
check, not a new global refinement or a thermodynamic-limit proof.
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


def select_case(payload: dict, source: Path) -> dict:
    if payload.get("status") != "complete":
        raise ValueError(f"input is not complete: {source}")
    parameters = payload["parameters"]
    if "N14_targeted_check" in payload:
        check = payload["N14_targeted_check"]
        lower = payload["values"][0]
        minimum = lower["minima"][0]
        return {
            "source": source,
            "T": float(check["T"]),
            "J": float(parameters["J"]),
            "Delta": float(parameters["Delta"]),
            "omega": float(parameters["omega"]),
            "h": float(check["h"]),
            "g_local": float(lower["g_local"]),
            "previous_N": 14,
            "g_previous": float(check["comparison"]["g_equal"]),
            "g_N12": float(minimum["g_equal"]),
            "g_NLCE": float(minimum["nlce"]["g_equal_aitken"]),
            "g_transfer": float(minimum["transfer"]["extrap_last3"]),
        }
    values = payload["values"]["comparison"]
    previous_N = int(parameters["N"])
    g_previous = float(values["g_equal"])
    return {
        "source": source,
        "T": float(parameters["T"]),
        "J": float(parameters["J"]),
        "Delta": float(parameters["Delta"]),
        "omega": float(parameters["omega"]),
        "h": float(parameters["h"]),
        "g_local": g_previous + float(values["depth_below_g_local"]),
        "previous_N": previous_N,
        "g_previous": g_previous,
        "g_N12": g_previous - float(values[f"N{previous_N}_minus_N12"]),
        "g_NLCE": g_previous - float(
            values[f"N{previous_N}_minus_NLCE_Aitken"]),
        "g_transfer": g_previous - float(
            values[f"N{previous_N}_minus_transfer_last3"]),
    }


def comparison(case: dict, g_value: float, N: int) -> dict:
    depth = case["g_local"] - g_value
    previous_N = case["previous_N"]
    change = g_value - case["g_previous"]
    return {
        "g_equal": g_value,
        "g_equal_minus_g_local": g_value - case["g_local"],
        "depth_below_g_local": depth,
        f"N{N}_minus_N{previous_N}": change,
        f"N{N}_minus_N12": g_value - case["g_N12"],
        f"N{N}_minus_NLCE_Aitken": g_value - case["g_NLCE"],
        f"N{N}_minus_transfer_last3": g_value - case["g_transfer"],
        f"signal_to_N{N}_N{previous_N}_change": (
            None if change == 0.0 else depth / abs(change)),
    }


def output_name(delta: float, N: int = 16) -> str:
    return f"upper-D{delta:.8g}".replace(".", "p") + f"-n{N}.json"


def run_case(case: dict, output_path: Path, progress_path: Path,
             thread_settings: dict, min_available_gib: float, N: int) -> dict:
    from ft_tc_32gb_reentrant_ed import peak_process_memory_bytes, physical_memory
    from ft_tc_ed import classical_periodic_free_energy
    from ft_tc_thermal_threshold import equal_coupling
    from ft_tc_translation_ed import free_energy, sector_dimensions, translation_data

    if output_path.exists():
        existing = json.loads(output_path.read_text(encoding="utf-8"))
        if existing.get("status") == "complete":
            print(f"skip complete {output_path}", flush=True)
            return existing
        raise RuntimeError(f"inspect incomplete output: {output_path}")

    dimensions = sector_dimensions(N)
    max_dimension = max(dimensions)
    max_complex_matrix_bytes = max_dimension ** 2 * 16
    heuristic_peak_gib = 6 * max_complex_matrix_bytes / GIB
    memory = physical_memory()
    required_gib = max(min_available_gib, 1.5 * heuristic_peak_gib)
    if memory.get("available") and memory["available_gib"] < required_gib:
        raise MemoryError(
            f"only {memory['available_gib']:.2f} GiB available; "
            f"require {required_gib:.2f} GiB")

    completed_sectors = []

    def report_sector(row: dict) -> None:
        completed_sectors.append(row)
        _write_json(progress_path, {
            "status": "running", "Delta": case["Delta"],
            "stage": f"N{N}_translation_sector_diagonalization",
            "last_completed_sector": row,
            "completed_unique_sectors": len(completed_sectors),
            "total_unique_sectors": N // 2 + 1,
        })
        print(
            f"Delta={case['Delta']:.8g} sector k={row['momentum']}/{N} "
            f"dim={row['dimension']} complete in {row['elapsed_seconds']:.1f} s",
            flush=True)

    print(
        f"Delta={case['Delta']:.8g}: exact N={N} translation-sector ED "
        f"at h={case['h']:.12g}", flush=True)
    started = time.perf_counter()
    f0 = classical_periodic_free_energy(
        case["T"], case["J"], case["Delta"], N)
    fh, details = free_energy(
        case["T"], case["J"], case["Delta"], case["h"], N,
        return_details=True, progress_callback=report_sector)
    g_value = equal_coupling(case["omega"], case["h"], f0, fh)
    if g_value is None:
        raise RuntimeError(f"N={N} finite-field free-energy gain is non-positive")
    elapsed = time.perf_counter() - started
    peak = peak_process_memory_bytes()
    source_dir = Path(__file__).parent
    payload = {
        "status": "complete",
        "model": "periodic_mixed_field_ising_translation_sector_ED",
        "units": "hbar=kB=1",
        "parameters": {
            "T": case["T"], "J": case["J"], "Delta": case["Delta"],
            "omega": case["omega"], "h": case["h"], "N": N,
            "seed": None,
        },
        "values": {
            "f_normal_per_site": f0,
            "f_finite_field_per_site": fh,
            "comparison": comparison(case, g_value, N),
        },
        "translation_decomposition": details,
        "memory_preflight": {
            "dense_full_matrix_gib_avoided": (
                ((1 << N) ** 2 * 8) / GIB),
            "max_sector_dimension_upper_bound": max_dimension,
            "max_complex_sector_matrix_gib_upper_bound": (
                max_complex_matrix_bytes / GIB),
            "heuristic_peak_gib_6x_complex_sector": heuristic_peak_gib,
            "required_available_gib": required_gib,
            "physical_memory_before_case": memory,
        },
        "runtime": {
            "elapsed_seconds": elapsed,
            "peak_process_memory_bytes": peak,
            "peak_process_memory_gib": None if peak is None else peak / GIB,
            "python": sys.version,
            "platform": platform.platform(),
            "thread_environment": thread_settings,
        },
        "scope": (
            f"complete_N{N}_finite_ring_spectrum_at_fixed_N12_minimum_h; "
            f"not_N{N}_global_refinement_or_thermodynamic_limit_proof"),
        "sources_sha256": {
            "input_json": _sha256(case["source"]),
            "ft_tc_upperbranch_n16.py": _sha256(Path(__file__)),
            "ft_tc_translation_ed.py": _sha256(
                source_dir / "ft_tc_translation_ed.py"),
            "ft_tc_ed.py": _sha256(source_dir / "ft_tc_ed.py"),
            "ft_tc_thermal_threshold.py": _sha256(
                source_dir / "ft_tc_thermal_threshold.py"),
        },
    }
    _write_json(output_path, payload)
    print(f"completed {output_path} in {elapsed:.1f} s", flush=True)
    return payload


def main() -> None:
    project_root = Path(__file__).resolve().parents[2]
    input_dir = project_root / "results/runs/2026-12-15-ft-tc-upperbranch-upgrade"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, nargs="+", default=[
        input_dir / "upper-D0p38-full-n14.json",
        input_dir / "upper-D0p3-full-n14.json",
    ])
    parser.add_argument("--N", type=int, default=16)
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--min-available-gib", type=float, default=8.0)
    args = parser.parse_args()
    if args.min_available_gib < 0:
        parser.error("min-available-gib must be non-negative")
    thread_settings = configure_threads(args.threads)
    output_dir = (args.output_dir.resolve() if args.output_dir is not None else
                  project_root / f"results/runs/2026-12-15-ft-tc-upperbranch-n{args.N}")
    status_path = output_dir / "status.json"
    progress_path = output_dir / "progress.json"
    started = time.time()
    _write_json(status_path, {
        "status": "running", "started_unix": started, "pid": os.getpid(),
        "inputs": [str(path.resolve()) for path in args.input],
    })
    try:
        cases = []
        for path in args.input:
            source = path.resolve()
            cases.append(select_case(
                json.loads(source.read_text(encoding="utf-8")), source))
        outputs = []
        for index, case in enumerate(cases, start=1):
            _write_json(progress_path, {
                "status": "running", "stage": "starting_slice",
                "completed_slices": index - 1, "total_slices": len(cases),
                "Delta": case["Delta"],
            })
            output = output_dir / output_name(case["Delta"], args.N)
            outputs.append(str(output.resolve()))
            run_case(case, output, progress_path, thread_settings,
                     args.min_available_gib, args.N)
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
