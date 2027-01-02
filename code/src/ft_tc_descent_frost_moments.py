"""Temporary integer moments for the cold optical test; reproducible, never used as a finite-ring extrapolation."""
import argparse
import hashlib
import json
from pathlib import Path
import zlib
from ft_tc_crossing_moments import coefficients, sha
from ft_tc_scale_field import provenance
from ft_tc_global_report import write
from ft_tc_open_trace import demand

CODE = ("descent_frost_moments","crossing_moments","deep_trace","scale_field","global_report","open_trace")
PARAM = (1,236,24,42)


def compute(folder,n):
    folder.mkdir(parents=True,exist_ok=True)
    info = provenance(CODE)
    raw = coefficients(n,PARAM,True)
    data = json.dumps(raw,separators=(",",":")).encode("ascii")
    check = hashlib.sha256(data).hexdigest()
    with (folder/f"ring{n}.z").open("xb") as f:
        f.write(zlib.compress(data,3))
    demand(provenance(CODE)==info,"source drift")
    write(folder/f"ring{n}.json",dict(**info,passed=True,n=n,settings=PARAM,unpacked=check))


def get(folder,n):
    rec = json.loads((folder/f"ring{n}.json").read_bytes())
    demand(rec['passed'] and rec['n']==n and tuple(rec['settings'])==PARAM and
           rec['hashes']==provenance(CODE)['hashes'],"moments")
    data = zlib.decompress((folder/f"ring{n}.z").read_bytes())
    demand(hashlib.sha256(data).hexdigest()==rec["unpacked"],"moments changed")
    return json.loads(data),rec["unpacked"]


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    for j in (6,7):
        compute(parser.parse_args().output,j)
