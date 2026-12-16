"""Audit saved main-slice runs and produce standalone, explicitly diagnostic figures."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np

from ft_tc_main_slice import sha256, write_json
from ft_tc_normal_curvature import normal_curvature


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def audit(run, root):
    status = read(run / "status.json")
    if status["status"] != "complete":
        raise RuntimeError("cannot report an incomplete production batch")
    metadata = status["provenance"]
    version = metadata["code_version"]
    expected = {name: hashlib.sha256(subprocess.check_output(
        ["git", "show", f"{version}:code/src/{name}"], cwd=root)).hexdigest()
        for name in metadata["source_sha256"]}
    config_hash = hashlib.sha256(subprocess.check_output(
        ["git", "show", f"{version}:code/configs/ft-tc-main-slice.json"], cwd=root)).hexdigest()
    if expected != metadata["source_sha256"] or config_hash != metadata["config_sha256"]:
        raise RuntimeError("source/config hash mismatch")
    config = read(run / "config.json")
    cases = []
    for case in config["cases"]:
        for N in config["sizes"]:
            path = run / f"{case['label']}-N{N}.json"
            result = read(path)
            if result["provenance"] != metadata:
                raise RuntimeError(f"inconsistent case provenance: {path}")
            p = result["parameters"]
            if p["T"] != case["T"] or p["N"] != N:
                raise RuntimeError("case parameter mismatch")
            cases.append(result)
    return config, cases, {"status": "passed", "code_version": version,
                           "source_sha256": expected, "config_sha256": config_hash,
                           "run_files_sha256": {p.name: sha256(p) for p in sorted(run.glob("*.json"))}}


def csv_file(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    run = args.run_dir.resolve()
    output = run.parent
    config, cases, audited = audit(run, root)
    write_json(output / "audit.json", audited)
    old_path = root / "results/runs/2026-11-23-ft-tc-stationary/stationary-sweep.json"
    old = read(old_path)
    inventory = []
    for row in old["values"]:
        point = row["minima"][0] if row["minima"] else None
        interior_resolved = point is not None and row["depth_below_g_local"] > 0
        inventory.append({"T": row["T"], "g_local_infinite": row["g_local"],
                          "old_h_interior": point["h_star"] if interior_resolved else None,
                          "old_g_interior": point["g_equal"] if interior_resolved else None,
                          "old_complete_landscape_saved": False,
                          "new_landscape_saved": True})
    csv_file(output / "inventory.csv", inventory)
    boundaries, equilibrium, diagnostics = [], [], []
    for row in sorted(cases, key=lambda r: (r["parameters"]["T"], r["parameters"]["N"])):
        p = row["parameters"]
        coarse, fine = row["levels"][0], row["levels"][-1]
        eq = fine["equal_scan"]["best"]
        boundaries.append({"T": p["T"], "N": p["N"],
                           "g_local_infinite": row["g_local_infinite"],
                           "g_equal_grid_minimum": eq["value"], "h_at_minimum": eq["h"],
                           "minimum_kind": eq["kind"],
                           "depth_to_infinite_local": row["g_local_infinite"]-eq["value"],
                           "grid_g_change": abs(coarse["equal_scan"]["best"]["value"]-eq["value"])})
        grid_drifts = []
        unresolved = 0
        for a, b in zip(coarse["landscapes"], fine["landscapes"]):
            drift = abs(a["best"]["phi"]-b["best"]["phi"])
            # Degenerate minima form a set; do not interpret switching argmins as a location error.
            tied = "near_degeneracy_unresolved" in (a["status"], b["status"])
            if not tied:
                grid_drifts.append(drift)
            else:
                unresolved += 1
            side = b["best_nonzero"]
            equilibrium.append({"T": p["T"], "N": p["N"], "g": b["g"], "offset": b["offset"],
                                "phi_best": b["best"]["phi"], "D_min": b["best"]["value"],
                                "phi_nonzero": side["phi"] if side else None,
                                "D_nonzero": side["value"] if side else None,
                                "status": b["status"], "raw_grid_argmin_drift": drift})
        diagnostics.append({"T": p["T"], "N": p["N"],
                            "max_resolved_grid_phi_drift": max(grid_drifts, default=0),
                            "near_degenerate_g_count": unresolved,
                            "evaluations": row["evaluations"], "elapsed_seconds": row["elapsed_seconds"]})
    csv_file(output / "boundary-anchors.csv", boundaries)
    csv_file(output / "equilibrium.csv", equilibrium)
    csv_file(output / "diagnostics.csv", diagnostics)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.4), layout="constrained")
    colors = plt.colormaps["coolwarm"](np.linspace(.05, .95, len(config["g_offsets"])))
    for col, T in enumerate((.25, .265)):
        row12 = next(row for row in cases if row["parameters"]["T"] == T and row["parameters"]["N"] == 12)
        fields = np.array([p["h"] for p in row12["spin_free_energy_samples"]])
        free = np.array([p["f"] for p in row12["spin_free_energy_samples"]])
        selected = fields <= .36
        for color, data in zip(colors, row12["levels"][-1]["landscapes"]):
            difference = fields**2/(16*data["g"]**2) + free-row12["f0_same_N"]
            axes[0, col].plot(fields[selected], difference[selected]*1e6, color=color,
                              label=f"{data['offset']*1e6:+.0f}")
        axes[0, col].axhline(0, color=".3", lw=.6)
        axes[0, col].set(xlabel=r"$h=4g\varphi$", ylabel=r"$10^6[\Psi_g(h)-\Psi_g(0)]$",
                         title=f"T={T}, N=12: free-energy differences")
        axes[0, col].set_ylim((-5, 5) if T == .25 else (-4, 12))
        axes[0, col].legend(title=r"$10^6(g-g_{ref})$", ncol=3, fontsize=8, title_fontsize=9)
        for N, marker, color in ((10, "s", "#b35d21"), (12, "o", "#245e91")):
            rows = [p for p in equilibrium if p["T"] == T and p["N"] == N]
            resolved = [p for p in rows if p["status"] != "near_degeneracy_unresolved"]
            axes[1, col].scatter([p["offset"]*1e6 for p in resolved], [p["phi_best"] for p in resolved],
                                 marker=marker, color=color, label=f"N={N}", s=35)
            for p in rows:
                if p["status"] == "near_degeneracy_unresolved":
                    axes[1, col].scatter([p["offset"]*1e6]*2, [0, p["phi_nonzero"]],
                                         marker=marker, facecolors="none", edgecolors=color, s=55)
        axes[1, col].set(xlabel=r"$10^6(g-g_{ref})$", ylabel=r"$|\varphi_{eq}|$ (finite-ring diagnostic)",
                         title="Open markers: near-degenerate minima; no unique selection")
        axes[1, col].legend()
    fig.suptitle("FT-TC main slice: complete finite-ring spectra in the cavity potential", fontsize=13)
    for ext in ("png", "pdf"):
        fig.savefig(output / f"landscapes-draft.{ext}", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.3, 5.2), layout="constrained")
    temperatures = np.linspace(.244, .267, 200)
    local = [normal_curvature(float(T), -.2, .2, 1, 0)["g_local"] for T in temperatures]
    ax.plot(temperatures, local, "--", color=".4", label="Infinite-chain local threshold (analytic)")
    for N, color, marker in ((10, "#b35d21", "s"), (12, "#245e91", "o")):
        first_order = [p for p in boundaries if p["N"] == N and p["T"] < .257 and p["minimum_kind"] == "interior"]
        ax.scatter([p["T"] for p in first_order], [p["g_equal_grid_minimum"] for p in first_order],
                   color=color, marker=marker, s=45, label=f"Finite-h equality minima, N={N}")
    ax.scatter([.257263616274686], [.48880204310005765], color="#965c9d", marker="*", s=150,
               label="Thermal tricritical candidate")
    continuous = [p for p in boundaries if p["N"] == 12 and p["T"] > .258]
    ax.scatter([p["T"] for p in continuous], [p["g_local_infinite"] for p in continuous],
               facecolors="none", edgecolors="#245e91", s=65, label="Continuous-side local anchors")
    ax.set(xlabel="Temperature T", ylabel="Coupling g", title=r"$J=-0.2,\ \Delta=0.2,\ \omega=1$: boundary anchors")
    ax.legend(fontsize=9)
    ax.text(.02, .025, "Markers are anchors; no interpolated global phase boundary is claimed.",
             transform=ax.transAxes, fontsize=8)
    for ext in ("png", "pdf"):
        fig.savefig(output / f"main-slice-anchors-draft.{ext}", dpi=180)
    plt.close(fig)
    write_json(output / "report-provenance.json", {
        "script_sha256": sha256(__file__), "matplotlib": matplotlib.__version__,
        "old_inventory_source_sha256": sha256(old_path),
        "input_hashes": audited["run_files_sha256"],
        "scope": "draft figures, numerical diagnostics only; C04 evidence grade unchanged"})
    print(json.dumps({"audit": "passed", "cases": len(cases), "equilibrium_points": len(equilibrium),
                      "max_grid_phi_drift_resolved": max(r["max_resolved_grid_phi_drift"] for r in diagnostics)}, indent=2))


if __name__ == "__main__":
    main()
