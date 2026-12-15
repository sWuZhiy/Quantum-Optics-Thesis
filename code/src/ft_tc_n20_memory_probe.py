"""Controlled memory probe for one N=20 translation sector.

This is a resource benchmark, not a complete N=20 thermal calculation.  It
builds one exact momentum block and optionally requests all eigenvalues while
writing stage checkpoints.  An external monitor should enforce a system-memory
floor during the diagonalization attempt.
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


def theoretical_plan(N: int, momentum: int, dimension: int,
                     complex_matrix: bool) -> dict:
    itemsize = 16 if complex_matrix else 8
    matrix_bytes = dimension * dimension * itemsize
    return {
        "N": N,
        "momentum": momentum,
        "hilbert_dimension": 1 << N,
        "sector_dimension": dimension,
        "matrix_dtype": "complex128" if complex_matrix else "float64",
        "matrix_bytes": matrix_bytes,
        "matrix_gib": matrix_bytes / GIB,
        "scope": "one_translation_sector_only_not_complete_thermal_spectrum",
    }


def main() -> None:
    project_root = Path(__file__).resolve().parents[2]
    default_output = project_root / "results/runs/2026-12-15-ft-tc-n20-memory-probe"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--N", type=int, default=20)
    parser.add_argument("--momentum", type=int, default=0)
    parser.add_argument("--J", type=float, default=-0.2)
    parser.add_argument("--Delta", type=float, default=0.38)
    parser.add_argument("--h", type=float, default=0.12295325147361677)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--output-dir", type=Path, default=default_output)
    parser.add_argument("--build-only", action="store_true")
    args = parser.parse_args()
    thread_settings = configure_threads(args.threads)

    import numpy as np
    from ft_tc_32gb_reentrant_ed import peak_process_memory_bytes, physical_memory
    from ft_tc_translation_ed import allowed_orbits, sector_matrix

    output_dir = args.output_dir.resolve()
    status_path = output_dir / "status.json"
    result_path = output_dir / "probe-result.json"
    started_wall = time.time()
    started = time.perf_counter()
    _write_json(status_path, {
        "status": "running", "stage": "planning", "pid": os.getpid(),
        "started_unix": started_wall,
    })
    try:
        selected = allowed_orbits(args.N, args.momentum)
        real_sector = args.momentum == 0 or 2 * args.momentum == args.N
        plan = theoretical_plan(
            args.N, args.momentum, int(selected.size), not real_sector)
        _write_json(status_path, {
            "status": "running", "stage": "building_matrix", "pid": os.getpid(),
            "started_unix": started_wall, "plan": plan,
            "physical_memory": physical_memory(),
        })
        build_started = time.perf_counter()
        matrix = sector_matrix(
            args.J, args.Delta, args.h, args.N, args.momentum)
        build_seconds = time.perf_counter() - build_started
        after_build = {
            "physical_memory": physical_memory(),
            "peak_process_memory_bytes": peak_process_memory_bytes(),
        }
        _write_json(status_path, {
            "status": "running", "stage": (
                "build_complete" if args.build_only else "diagonalizing"),
            "pid": os.getpid(), "started_unix": started_wall,
            "plan": plan, "build_seconds": build_seconds,
            "after_build": after_build,
        })
        print(
            f"built N={args.N} k={args.momentum} dim={matrix.shape[0]} "
            f"{matrix.nbytes / GIB:.3f} GiB in {build_seconds:.1f} s",
            flush=True)
        eigen_summary = None
        diagonalization_seconds = None
        if not args.build_only:
            diagonalization_started = time.perf_counter()
            eigenvalues = np.linalg.eigvalsh(matrix)
            diagonalization_seconds = time.perf_counter() - diagonalization_started
            eigen_summary = {
                "count": int(eigenvalues.size),
                "minimum": float(eigenvalues[0]),
                "maximum": float(eigenvalues[-1]),
                "sum": float(eigenvalues.sum()),
            }
            print(
                f"diagonalized sector in {diagonalization_seconds:.1f} s",
                flush=True)
        peak = peak_process_memory_bytes()
        payload = {
            "status": "complete",
            "parameters": vars(args) | {"output_dir": str(output_dir)},
            "plan": plan,
            "build_seconds": build_seconds,
            "diagonalization_seconds": diagonalization_seconds,
            "eigenvalue_summary": eigen_summary,
            "runtime": {
                "total_seconds": time.perf_counter() - started,
                "peak_process_memory_bytes": peak,
                "peak_process_memory_gib": None if peak is None else peak / GIB,
                "physical_memory_after": physical_memory(),
                "python": sys.version,
                "numpy": np.__version__,
                "platform": platform.platform(),
                "thread_environment": thread_settings,
                "seed": None,
            },
            "sources_sha256": {
                "ft_tc_n20_memory_probe.py": _sha256(Path(__file__)),
                "ft_tc_translation_ed.py": _sha256(
                    Path(__file__).parent / "ft_tc_translation_ed.py"),
            },
            "interpretation_limit": (
                "one sector is a memory/time feasibility probe; a finite-T free "
                "energy requires every independent momentum sector"),
        }
        _write_json(result_path, payload)
        _write_json(status_path, {
            "status": "complete", "stage": "complete", "pid": os.getpid(),
            "started_unix": started_wall, "finished_unix": time.time(),
            "result": str(result_path),
        })
    except BaseException as exc:
        _write_json(status_path, {
            "status": "failed", "stage": "failed", "pid": os.getpid(),
            "started_unix": started_wall, "finished_unix": time.time(),
            "error": f"{type(exc).__name__}: {exc}",
            "traceback": traceback.format_exc(),
        })
        raise


if __name__ == "__main__":
    main()
