"""Extend the comparison field to all beta below 20/3."""
import argparse
import json
from pathlib import Path

from ft_tc_strong_window_nodes import DEPTH, LABELS, PANELS, MODULES, S, demand, encode
from ft_tc_scale_field import provenance

EXTENDED = {name:PANELS[base]._replace(label="0.3995") for name,base in
            (("neighbor-mid","root"),("neighbor-warm","warm"),("neighbor-hot","hot"))}
SOURCES = (*MODULES,"strong_window_more")


def generate(name,path):
    spec = EXTENDED[name]
    data = provenance(SOURCES)
    rows = []
    for i in range(spec.n):
        rows.append(encode(spec,i))
        if (i+1)%32==0:
            print(name,i+1,"of",spec.n,flush=True)
    demand(data["hashes"]==provenance(SOURCES)["hashes"],"source drift")
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(dict(**data,spec=spec._asdict(),depth=DEPTH,scale=S,labels=LABELS,
                       rows=rows),stream,separators=(",",":"))
        stream.write("\n")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    for label in EXTENDED:
        path = args.output/("window-"+label+".json")
        if path.exists():
            raise FileExistsError(path)
        generate(label,path)
