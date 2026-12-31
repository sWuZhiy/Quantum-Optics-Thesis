"""Replay the ten new FT-TC scans used to test an affine width and a common field.

Each row records one independent coupling scan. The centering strategy only
selects supplementary checks. Classification comes from the saved free energies.
Rows that fail a numerical test remain visible with order="unresolved".
"""
import argparse
import json
from pathlib import Path

from ft_tc_width import ROOT, RUNS, read, refine_local, replay, require, sha256


VERSION = "0f46d8dcd5e9c1b3ca143fb20179dd6f632e2f4a"
SCANS = RUNS/"2027-01-01-ft-tc-bend"/"scans"
# Do not interpret T2572 or T2575 as a temperature in thousandths.
JOBS = {
    "T247-D120": (.247, .120, "local"),
    "T247-D140": (.247, .140, "onset"),
    "T247-D290": (.247, .290, "onset"),
    "T247-D304": (.247, .304, "local"),
    "T253-D213": (.253, .213, "onset"),
    "T255-D213": (.255, .213, "onset"),
    "T256-D213": (.256, .213, "onset"),
    "T257-D213": (.257, .213, "onset"),
    "T2572-D213": (.2572, .213, "onset"),
    "T2575-D213": (.2575, .213, "local"),
}


def check_identity(name, state, status, precision):
    t, delta, center = JOBS[name]
    require((state["name"], state["phase"], state["exit"]) == (name, "complete", 0),
            f"incomplete or mislabeled job {name}")
    meta, cfg = status["provenance"], status["config"]
    require(meta["code_version"] == precision["code_version"] == VERSION,
            f"version drift for {name}")
    require(meta["config_name"] == f"ft-tc-bend-{name}.json" and cfg["Delta"] == delta,
            f"wrong configuration for {name}")
    require(len(cfg["cases"]) == len(precision["cases"]) == 1, f"case count for {name}")
    case = cfg["cases"][0]
    require(case["T"] == float(precision["cases"][0]["T"]) == t and case["center"] == center,
            f"temperature or scan center mismatch for {name}")


def replay_job(name):
    folder = SCANS/name
    check_identity(name, read(folder/"progress.json"), read(folder/"run/status.json"),
                   read(folder/"precision.json"))
    t, delta, center = JOBS[name]
    row = replay(folder, delta, t)
    if center == "local":
        path = folder/"supplement.json"
        try:
            refine_local(row, folder, path)
        except ValueError as exc:
            # Only numerical disagreements can be reported as inconclusive.
            # Hash, identity and coverage failures must stop the replay.
            if str(exc) not in {"resolved lower candidate must not be discarded",
                                "decimal sign or window disagreement",
                                "inconsistent refined onset"}:
                raise
            row["initial"] = {key: row[key] for key in ("onset", "order", "issues")}
            row["order"] = "unresolved"
            row["issues"] = [*row["issues"], str(exc)]
            row["recheck"] = dict(file=path.relative_to(ROOT).as_posix(),
                                  sha256=sha256(path), error=str(exc))
    require((row["T"], row["delta"], row["version"]) == (t, delta, VERSION),
            f"mismatched replay row for {name}")
    return row


def evaluate():
    rows = []
    for name in JOBS:
        row = replay_job(name)
        print(name, row["order"], row["issues"], flush=True)
        rows.append(row)
    require(len({(r["T"], r["delta"]) for r in rows}) == 10, "duplicate or missing sample")
    src = Path(__file__).resolve()
    sources = (src, *(src.with_name(f"ft_tc_{module}.py") for module in
                      ("width", "width_decimal", "isotherm", "transfer_precision",
                       "transfer_report", "transfer_slice", "main_slice", "main_slice_report")))
    return dict(seed=None, source_sha256={p.name: sha256(p) for p in sources}, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    out = parser.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    report = evaluate()
    with out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, allow_nan=False, indent=2)
        f.write("\n")
