"""One scheduled task per ring. No shell, no global environment changes."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from datetime import datetime, timezone

BASE = "894047b30871cb483e2f4f82dd1d74f0be1a599a"


def stamp():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(delta,n):
    if delta not in ('0.40005','0.4001') or n not in ('P','Q'):
        raise ValueError("unknown setting")
    root = Path(__file__).resolve().parent
    src = root/"ft_tc_deep_light12_plain.py"
    folder = root/"results"/f"{delta[2:]}-{n}"
    folder.mkdir(parents=True,exist_ok=False)
    state = dict(delta=delta,N=12,station=n,start=stamp(),base=BASE,sha256=sha(src),phase="running",
                 python=sys.version.split()[0],seed=None)
    def save():
        (folder/"status.json").write_text(json.dumps(state,indent=2)+"\n",
                                          encoding="ascii",newline="\n")
    result = folder/f"light12-{delta[2:]}-{n}.json"
    args = [sys.executable,"-u",str(src),"--delta",delta, "--station",n,"--base",BASE,"--output",str(result)]
    with (folder/"stdout.log").open("xb") as out,(folder/"stderr.log").open("xb") as err:
        proc = subprocess.Popen(args,stdout=out,stderr=err)
        state["pid"] = proc.pid
        save()
        rc = proc.wait()
    state.update(end=stamp(),exit=rc,phase="failed" if rc else "complete")
    if not rc:
        state["hash"] = sha(result)
    save()
    return rc


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--delta",required=True)
    parser.add_argument("--station",required=True)
    args = parser.parse_args()
    sys.exit(run(args.delta,args.station))
