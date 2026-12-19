"""Summarize the bracket runs into a (T, Delta) tricritical-line table and plot."""
import csv
import json
from pathlib import Path

from ft_tc_main_slice import write_json, sha256
from ft_tc_sextic_infinite import infinite_coefficients

J = -0.2
RUNS = {
    0.15: "results/runs/2026-12-18-ft-tc-transfer-bracket-D015/run",
    0.20: "results/runs/2026-12-19-ft-tc-transfer-bracket-020tight/run",
    0.25: "results/runs/2026-12-18-ft-tc-transfer-bracket-D025/run",
    0.30: "results/runs/2026-12-18-ft-tc-transfer-bracket-D030/run",
    0.35: "results/runs/2026-12-18-ft-tc-transfer-bracket-D035/run",
    0.38: "results/runs/2026-12-18-ft-tc-transfer-bracket-D038/run",
    0.39: "results/runs/2026-12-19-ft-tc-transfer-bracket-D039/run",
}
# Delta=.15: the L=13 run is unresolved (NLCE window); recorded values come from
# the L=14 (continuous side) / L=15 (first-order side) reruns in the D015 README.
OVERRIDES = {
    0.15: {"depth_first_order": 5.0933811668318896e-08,
           "depth_ratio": 64.12556275121617,
           "min_probe_ratio_low": 13.8,
           "min_probe_ratio_high": 15.5},
}
OUT = Path("results/runs/2026-12-18-ft-tc-bracket-summary")


def t_upper(delta):
    lo, hi = 0.05, 0.35
    flo = infinite_coefficients(lo, J, delta)["a4"]
    fhi = infinite_coefficients(hi, J, delta)["a4"]
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        fm = infinite_coefficients(mid, J, delta)["a4"]
        if (fm > 0) == (fhi > 0):
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return 0.5 * (lo + hi)


def main():
    rows = []
    for delta, d in RUNS.items():
        files = sorted(Path(d).glob("T0.*.json"))
        data = [json.loads(f.read_text(encoding="utf-8")) for f in files]
        # lower T = first-order side (has onset_check), higher T = continuous
        data.sort(key=lambda v: v["T"])
        lo, hi = data
        oc = lo.get("onset_check")

        def min_ratio(side):
            vals = [p["D"]["ratio"] for p in side["probes"]
                    if p["offset"] != 0 and "D" in p]
            return min(vals) if vals else None

        row = {
            "Delta": delta,
            "T_upper_zero_field": t_upper(delta),
            "T_low_first_order": lo["T"],
            "T_high_continuous": hi["T"],
            "bracket_width": hi["T"] - lo["T"],
            "depth_first_order": oc["depth"]["values"]["main"] if oc else None,
            "depth_ratio": oc["depth"]["ratio"] if oc else None,
            "jump_phi": next(p for p in lo["probes"] if p["offset"] == 0)["tracks"]["fine"]["phi"],
            "a4_low": lo["coefficients"]["a4"],
            "a4_high": hi["coefficients"]["a4"],
            "a6_low": lo["coefficients"]["a6"],
            "min_probe_ratio_low": min_ratio(lo),
            "min_probe_ratio_high": min_ratio(hi),
        }
        row.update(OVERRIDES.get(delta, {}))
        rows.append(row)
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "summary.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    write_json(OUT / "summary.json", {"rows": rows,
        "source_sha256": sha256(Path(__file__))})
    print(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
