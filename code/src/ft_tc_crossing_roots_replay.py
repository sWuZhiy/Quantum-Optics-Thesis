"""Replay the interval checks in memory without replacing archived results.

Use --nodes to recompute the fixed-edge coefficient tables. The periodic
traces, open traces and the 512 three-moment sample rows are inputs.
"""
import argparse
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import ft_tc_crossing_roots as roots
import ft_tc_crossing_roots_amplitude as amplitude
import ft_tc_crossing_roots_audit as audit
import ft_tc_crossing_roots_channel as channel
import ft_tc_crossing_roots_channelnodes as channelnodes
import ft_tc_crossing_roots_cold as cold
import ft_tc_crossing_roots_continuous as continuous
import ft_tc_crossing_roots_fold as fold
import ft_tc_crossing_roots_foldnodes as foldnodes
import ft_tc_crossing_roots_interior as interior
import ft_tc_crossing_roots_laws as laws
import ft_tc_crossing_roots_schur as schur
import ft_tc_crossing_roots_warm as warm
from ft_tc_global_report import ROOT
from ft_tc_open_trace import demand
from ft_tc_upper_join import verified

JOBS={"cold":cold,"warm":warm,"roots":roots,"fold":fold,"continuous":continuous,
      "amplitude":amplitude,"interior":interior,"laws":laws,"channel":channel,"audit":audit}


def clean(obj):
    return {k:v for k,v in obj.items() if k not in ("base","python")}


def compare(path,out):
    read=lambda p:json.loads(gzip.decompress(p.read_bytes()))
    demand(clean(read(path))==clean(read(out)),str(path))
    print("matched",path.name,flush=True)


def run(names,nodes):
    if nodes:
        temp=ROOT/"tmp"
        temp.mkdir(exist_ok=True)
        with TemporaryDirectory(prefix="crossing-roots-",dir=temp) as folder:
            p=Path(folder)/"nodes.json.gz"
            schur.save(p)
            compare(roots.HERE/p.name,p)
            for z in (0,*foldnodes.EXTRA):
                p=Path(folder)/f"coeff{z}.json.gz"
                foldnodes.run(z,p)
                compare(foldnodes.HOME/p.name,p)
            p=Path(folder)/channel.TABLE.name
            channelnodes.run(p)
            compare(channel.TABLE,p)
    for name in names:
        path=roots.HERE/(name+".json")
        archived=verified(path)
        fresh=JOBS[name].run()
        demand(clean(fresh)==clean(archived),str(path))
        print("matched",path.name,flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--nodes",action="store_true")
    cli.add_argument("--only",nargs="+",choices=list(JOBS))
    args=cli.parse_args()
    run(args.only or list(JOBS),args.nodes)
