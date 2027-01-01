"""Independent verification with standing waves, MRRR and scalar contractions."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy

import ft_tc_deep_light12_plain as plain
from ft_tc_low_photon import ROOT, J, require, distance

INITIAL = ROOT/"results/runs/2027-01-01-ft-tc-lower/photon.json"


def verify(row, controls):
    n, g, t = row["N"], row["g"], row["T"]
    ref = row["fine"]
    levels = ref["levels"]
    s = plain.safe.safe_spectrum(n, float(row["delta"]), g, levels, "evr", verbose=False)
    alt, rho = plain.analyze(s, t, row["P"], row["Q"])
    times = t+np.array(ref["offsets"])
    checked = plain.thermal(s, times)
    require(len(times) == 57 and len(rho) == len(times), "temperature set")
    report = dict(N=n, delta=row["delta"], station=row["station"], levels=levels,
                  temperature_count=len(times), virial_error=s.virial_error,
                  max_absolute_readout=float(np.max(abs(checked["data"]-ref["readouts"]))))
    for k in ("data", "slopes", "orders_1_3_5", "false_match_h", "shot_std"):
        report["relative_"+k] = float(np.max(abs(np.array(alt[k])/np.array(ref[k])-1)))
        require(report["relative_"+k] < 1e-8, "disagreement in "+k)
    require(report["max_absolute_readout"] < 1e-11 and
            alt["center_peaks"] == ref["center_peaks"], "Gibbs readouts")
    if row["delta"] == "0.4001":
        original = next(u for u in controls if u["N"] == n and u["peak"] == row["station"]
                        and u["delta"] == row["delta"])
        require(original["levels"] == levels and original["g"] == g and
                original["T"] == t, "nominal parameters")
        saved = np.zeros((levels, levels))
        for j, values in enumerate(original["rho_upper_same_parity"]):
            saved[j, j::2] = saved[j::2, j] = values
        d = distance(saved, rho[ref["offsets"].index(0.)])
        require(d < 1e-10, "archived marginal")
        report["distance_previous_marginal"] = d
    return report


def run(path):
    data = json.loads(path.read_bytes())
    initial = json.loads(INITIAL.read_bytes())
    require(data["passed"] and initial["passed"] and len(data["rows"]) == 16, "inputs")
    rows = []
    for row in data["rows"]:
        report = verify(row, initial["rows"])
        rows.append(report)
        print(report, flush=True)
    sources = (Path(__file__).resolve(), path, INITIAL,
               *(ROOT/"code/src"/f for f in ("ft_tc_low_photon.py", "ft_tc_deep_light.py",
                 "ft_tc_deep_light12.py", "ft_tc_deep_light12_safe.py", "ft_tc_deep_light12_plain.py")))
    return dict(base=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                text=True).strip(), hashes={p.relative_to(ROOT).as_posix():
                hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}, seed=None,
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                passed=True, J=J, omega=1, driver="evr", blas_limit=1, rows=rows,
                scope="Compare all previous N<=10 sweeps at the larger cutoff. "
                      "Independent basis, eigensolver and reductions. Same observables.",
                run="python code/src/ft_tc_deep_light_replay.py --input "+
                    path.relative_to(ROOT).as_posix()+" --output <path>")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.input.resolve())
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
