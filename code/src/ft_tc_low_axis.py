"""Exchange T and g independently at the nominal P/Q settings of a finite ring."""
import argparse
from pathlib import Path
import os
import subprocess
import platform
import hashlib
import json

if __name__ == "__main__":
    for option in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
        os.environ[option] = "1"

import numpy as np
import scipy
from ft_tc_low_photon import ROOT, J, sample, distance, require


def restore(row):
    r = np.zeros((row["levels"],)*2)
    for i,vals in enumerate(row["rho_upper_same_parity"]):
        r[i,i::2] = r[i::2,i] = vals
    require(abs(np.trace(r)-1)<1e-12 and np.min(np.linalg.eigvalsh(r))>-1e-12,
            "invalid thermal state")
    return r


def split(values):
    """Two possible axis orders; the average of both allocates half the interaction."""
    p,a,b,q = (values[k] for k in ("PP","PQ","QP","QQ"))
    heat = (a-p+q-b)/2
    field = (b-p+q-a)/2
    require(abs(heat+field-(q-p))<1e-13,"scalar identity")
    return dict(Q_minus_P=q-p,T_contribution=heat,g_contribution=field,
                mixed=q-a-b+p,T_at_gP=a-p,T_at_gQ=q-b,g_at_TP=b-p,g_at_TQ=q-a)


def summarize(rows):
    """First index selects coupling. Second selects the preparation temperature."""
    n = rows["PP"]["N"]
    for i in ("P","Q"):
        for j in ("P","Q"):
            a = rows[i+j]
            require(a["g"]==rows[i+i]["g"] and a["T"]==rows[j+j]["T"]
                    and a["N"]==n and a["delta"]==rows["PP"]["delta"],"coordinate")
    states = {k:restore(v) for k,v in rows.items()}
    def diff(i,j):
        return distance(states[i],states[j])
    d = dict(diagonal=diff("PP","QQ"),T_at_gP=diff("PP","PQ"),
             T_at_gQ=diff("QP","QQ"),g_at_TP=diff("PP","QP"),g_at_TQ=diff("PQ","QQ"))
    for a,b in ((d["T_at_gP"],d["g_at_TQ"]),(d["T_at_gQ"],d["g_at_TP"])):
        require(abs(a-b)-1e-13<=d["diagonal"]<=a+b+1e-13,"trace triangle")
    d["min_T_over_max_g"] = min(d["T_at_gP"],d["T_at_gQ"])/max(d["g_at_TP"],d["g_at_TQ"])
    vals = {k:v["mean_n"]/n for k,v in rows.items()}
    return dict(delta=rows["PP"]["delta"],N=n,trace_distance=d,photon_density=vals,
                decomposition=split(vals),rms_phi=split({k:v["rms_phi"] for k,v in rows.items()}),
                P_infinite={k:rows[k+k]["phi_jump"]**2 for k in ("P","Q")},
                mixed_states={k:rows[k] for k in ("PQ","QP")})


def run(path):
    raw = json.loads(path.read_bytes())
    for rel,val in raw["hashes"].items():
        require(hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()==val,"source hash")
    require(raw["passed"] and raw["J"]==J and raw["omega"]==1,"model")
    groups = {}
    for row in raw["rows"]:
        i = row["peak"]
        if i in ("P","Q"):
            groups.setdefault((row["delta"],row["N"]),{})[i+i] = row
    require(len(groups)==8,"two sections by four rings")
    results = []
    for (d,n),rows in groups.items():
        for i,j in (("P","Q"),("Q","P")):
            probe,_ = sample(n,d,i+j,rows[i+i]["g"],rows[j+j]["T"],None,(24,30))
            require(probe["cutoffs"][-1]["trace_change"]<1e-7 and probe["top_two"]<1e-15,
                    "photon truncation")
            rows[i+j] = probe
        out = summarize(rows)
        results.append(out)
        print(d,n,out["trace_distance"]["min_T_over_max_g"],
              out["decomposition"]["Q_minus_P"],flush=True)
    return dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,
                text=True).strip(),seed=None,J=J,omega=1,python=platform.python_version(),
                numpy=np.__version__,scipy=scipy.__version__,blas_limit=1,
                hashes={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in (Path(__file__).resolve(),path,Path(__file__).resolve().with_name(
                            "ft_tc_low_photon.py"))},passed=True,rows=results,
                scope="First index g setting, second index T. Mixed settings need not lie on coexistence.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True,help="path to photon.json")
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data = run(args.input.resolve())
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open("x",encoding="utf-8",newline="\n") as out:
        json.dump(data,out,indent=2,allow_nan=False)
        out.write("\n")
