"""Narrow the finite-ring Binder sign change using fresh fixed stations."""
import argparse
from pathlib import Path

from ft_tc_crossing_snapshots import (
    SOURCES, FOLD, CHART, TRACES, inputs, provenance, run, write,
)
from ft_tc_crossing_scaling_asymptotic import box, demand


def refine():
    rows = []
    for temperature in (".176", ".18", ".1805"):
        record = run(750, temperature, 800, ".255")
        rows.append(record)
        print(temperature, record["proof"]["U"], flush=True)
    demand(box(rows[0]["proof"]["U"]).hi < 0, "cold sign")
    demand(box(rows[-1]["proof"]["U"]).lo > 0, "warm sign")
    return dict(**provenance((*SOURCES, "crossing_window_refine"),
                              (FOLD, CHART, *inputs(TRACES, "weak", 8))),
                passed=True, rows=rows,
                scope="At least one zero by continuity. No root count or interpolation.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output, refine())
