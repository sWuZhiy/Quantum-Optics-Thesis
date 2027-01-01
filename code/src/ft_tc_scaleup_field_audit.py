"""Verify sources of the field analysis; optionally replay saved thermal reductions."""
import argparse
from importlib import import_module
import json
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

from ft_tc_global_report import sha,write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified

ORDER=("fold","sections","zero","witness_nodes","witness","factor","scan","activation")


def run(folder,replay=False):
    files=[]
    done=[]
    for key in (*ORDER,"plot"):
        path=folder/(key+".json")
        saved=verified(path)
        demand(saved["passed"],key)
        files.append(path)
        if key=="plot":
            for name,digest in saved["figures"].items():
                image=folder/name
                demand(sha(image)==digest,"image")
                files.append(image)
        elif replay:
            mod=import_module("ft_tc_scaleup_field"+("" if key=="scan" else "_"+key))
            inputs={"witness":[folder/"witness_nodes.json"],"factor":[folder/"sections.json"],
                    "scan":[folder],"activation":[folder/"gaps"]}
            fresh=mod.run(*inputs.get(key,[]))
            def payload(record):
                return {k:v for k,v in record.items() if k not in ("base","python")}
            actual=json.loads(json.dumps(payload(fresh),allow_nan=False))
            demand(payload(saved)==actual,key+" replay mismatch")
            done.append(key)
            print("verified",key,flush=True)
    for sub in ("worker","gaps"):
        files.extend(sorted((folder/sub).glob("*.ps1")))
    return dict(**provenance(("scaleup_field_audit","global_report","open_trace","scale_field",
                             "upper_join"),files),passed=True,replayed=done,
                scope="Saved spin tables and gaps are hashed, not regenerated. Figure integrity "
                      "is checked against its manifest. Replay checks deterministic reductions.")


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--input",required=True,type=Path)
    ap.add_argument("--output",required=True,type=Path)
    ap.add_argument("--replay",action="store_true")
    args=ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve(),args.replay))
