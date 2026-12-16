"""Independent fixed-field checks for the main-slice landscape batch."""
import argparse
import json
import os
from pathlib import Path
import platform
import sys
import time
import traceback

from ft_tc_main_slice import sha256, write_json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--code-version", required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8"))
    if len(set(config["trotter_slices"])) < 4:
        raise ValueError("independent extrapolation windows require at least four distinct M")
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = str(config["threads"])
    import numpy as np
    from ft_tc_global_stationary import nlce_check, transfer_check
    from ft_tc_thermal_threshold import equal_coupling
    from ft_tc_translation_ed import free_energy
    from ft_tc_transfer import classical_chain
    output = args.output_dir.resolve()
    if (output / "status.json").exists():
        raise FileExistsError("use a new output directory")
    sources = ["ft_tc_main_slice_crosscheck.py", "ft_tc_main_slice.py", "ft_tc_global_stationary.py",
               "ft_tc_translation_ed.py", "ft_tc_ed.py", "ft_tc_nlce.py",
               "ft_tc_thermal_threshold.py", "ft_tc_transfer.py", "ft_tc_normal_curvature.py"]
    metadata = {"code_version": args.code_version, "config_sha256": sha256(args.config),
                "source_sha256": {name: sha256(Path(__file__).parent / name) for name in sources},
                "python": sys.version, "numpy": np.__version__, "platform": platform.platform(),
                "threads": config["threads"], "seed": None}
    status = {"status": "running", "pid": os.getpid(), "started_unix": time.time(),
              "provenance": metadata, "completed": []}
    write_json(output / "status.json", status)
    write_json(output / "config.json", config)
    try:
        for case in config["cases"]:
            source = args.input_dir / f"{case['label']}-N12.json"
            data = json.loads(source.read_text(encoding="utf-8"))
            p = data["parameters"]
            T, J, Delta, omega = (p[key] for key in ("T", "J", "Delta", "omega"))
            if case["kind"] == "equality_minimum":
                point = data["levels"][-1]["equal_scan"]["best"]
                if point["kind"] != "interior":
                    raise RuntimeError("requested equality point is not an interior minimum")
                h, probe_g = point["h"], point["value"]
            else:
                landscape = next(r for r in data["levels"][-1]["landscapes"]
                                 if r["offset"] == case["offset"])
                h, probe_g = landscape["best"]["h"], landscape["g"]
                if h <= 0:
                    raise RuntimeError("positive-flank probe has no finite displacement")
            normal14 = free_energy(T, J, Delta, 0., config["N"])
            stage = {"status": "running", "case": case["label"], "stage": "N14"}
            write_json(output / "progress.json", stage)
            start = time.perf_counter()
            f14, details = free_energy(T, J, Delta, h, config["N"], return_details=True)
            g14 = equal_coupling(omega, h, normal14, f14)
            stage["stage"] = "NLCE"
            write_json(output / "progress.json", stage)
            nlce = nlce_check(T, J, Delta, omega, h, config["nlce_orders"])
            stage["stage"] = "Trotter_four_sizes"
            write_json(output / "progress.json", stage)
            transfer = transfer_check(T, J, Delta, omega, h, config["trotter_slices"])
            g12 = equal_coupling(omega, h, data["f0_same_N"],
                                 next(r["f"] for r in data["spin_free_energy_samples"] if r["h"] == h))
            result = {"parameters": {"T": T, "J": J, "Delta": Delta, "omega": omega,
                                     "h": h, "probe_g": probe_g, "N": config["N"]},
                      "g_equal_N12": g12, "g_equal_N14": g14,
                      "N14_minus_N12": g14-g12, "nlce": nlce, "transfer": transfer,
                      "D_N14_at_probe": omega*h*h/(16*probe_g*probe_g)+f14-normal14,
                      "D_NLCE_at_probe": omega*h*h/(16*probe_g*probe_g)+nlce["aitken"]-classical_chain(T,J,Delta),
                      "input_sha256": sha256(source), "input_filename": source.name,
                      "full_spectrum": details, "provenance": metadata,
                      "elapsed_seconds": time.perf_counter()-start,
                      "scope": config["scope"]}
            write_json(output / f"{case['label']}.json", result)
            status["completed"].append(case["label"])
            write_json(output / "status.json", status)
            print(f"completed {case['label']}: N14-N12={g14-g12:.3e}, window={transfer['window_spread']:.3e}", flush=True)
        status.update(status="complete", finished_unix=time.time(), exit_code=0)
        write_json(output / "progress.json", {"status": "complete"})
    except BaseException as exc:
        status.update(status="failed", finished_unix=time.time(), exit_code=1,
                      error=str(exc), traceback=traceback.format_exc())
        raise
    finally:
        write_json(output / "status.json", status)


if __name__ == "__main__":
    main()
