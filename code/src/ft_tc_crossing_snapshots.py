"""Focused finite-temperature Binder checks near the independent survey.

Each row is a separate exact-endpoint bracket. The mesh is an integration
resolution for the optical probability density, not a physical truncation.
"""
import argparse
from pathlib import Path

from ft_tc_crossing_scaling_measure import (
    SCRIPTS, TRACES, inputs, FOLD, CHART, measure, provenance, write
)
from ft_tc_crossing_scaling_turnback import bracket

SOURCES = (*SCRIPTS, "crossing_scaling_blind", "crossing_scaling_turnback",
           "crossing_snapshots")
STATIONS = (
    (180,".16",600,".34"), (200,".16",750,".32"),
    (238,".16",600,".32"), (290,".16",640,".31"),
    (750,".16",580,".255"), (750,".165",480,".255"),
    (750,".17",480,".255"), (750,".175",480,".255"),
    (750,".18",480,".255"), (750,".19",480,".255"),
    (750,".20",480,".255"), (750,".214",480,".255"),
)


def run(n,T,resolution,cap):
    state,record = measure(n,None,resolution,96,cap,(".04482",T,".427"))
    # Retain the summary of each bound. The two large discrete measures
    # are deterministic intermediates, reproducible by calling measure.
    record.pop("lower")
    record.pop("upper")
    record["proof"] = bracket(state)
    return record


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    for station in STATIONS:
        n,T,_,_=station
        path=args.output/f"n{n}-t{T[1:]}.json"
        if path.exists():
            raise FileExistsError(path)
        v=run(*station)
        write(path,dict(**provenance(SOURCES,(FOLD,CHART,*inputs(TRACES,"weak",8))),
                   passed=True,station=v,scope="Fixed temperature and size, no interpolation."))
        print(n,T,v["proof"]["U"],flush=True)
