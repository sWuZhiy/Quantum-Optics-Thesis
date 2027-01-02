"""Recheck the thermal-excess criterion on the pre-existing periodic tables."""
from pathlib import Path
import hashlib, json, subprocess, platform, argparse
import numpy as np
import scipy
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output",type=Path,required=True)
args = parser.parse_args()
folder = Path("results/runs/2027-01-02-ft-tc-review/peaks")
op = folder/"open.json"
rg = Path("results/runs/2027-01-01-ft-tc-scaleup/field/scan.json")
opened, periodic = (json.loads(p.read_bytes()) for p in (op,rg))
rows = []
for section in opened["rows"]:
    if section["delta"] == ".398":
        continue
    label = "0"+section["delta"]
    tab = next(z for z in periodic["cases"] if z["label"]==label)
    peaks = tab["accelerated"][-1]
    full = section["results"][-1]
    levels = []
    for stride in (1,2):
        x = np.asarray(periodic["T"])[::stride]
        y = np.asarray(tab["curve"])[::stride]
        P = CubicSpline(x,y[:,2])
        Q = CubicSpline(x,y[:,3])
        a,b = peaks["P_peak"]["T"],peaks["Q_peak"]["T"]
        tp = brentq(P.derivative(),a-.006,a+.006)
        tq = brentq(Q.derivative(),b-.006,b+.006)
        t = brentq(lambda t:(P(t)-P(0))/(P(tp)-P(0))-Q(t)/Q(tq),tp,tq)
        ratio = float(Q(t)/Q(tq))
        levels.append(dict(stride=stride,T_P=tp,T_Q=tq,T_equal=t,ratio=ratio,
                           minus_open=ratio-full["lift"]["fraction"],
                           gain_at_Q=float(P(tq)-P(0))))
    rows.append(dict(delta=label,n=peaks["n"],levels=levels))
if not all(row["levels"][0]["gain_at_Q"] < 0 and abs(row["levels"][0]["minus_open"])<.004
           and abs(row["levels"][0]["ratio"]-row["levels"][1]["ratio"])<.001
           for row in rows):
    raise ValueError("open/periodic diagnostic tolerance exceeded")
files = (Path(__file__).resolve().relative_to(Path.cwd()),op,rg)
result=dict(base=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
            python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
            seed=None,hashes={p.as_posix():sha(p) for p in files},rows=rows,passed=True,
            J=-.2,omega=1.,scope="Existing finite-ring curve, cubic splines on two temperature meshes.")
args.output.parent.mkdir(exist_ok=True,parents=True)
with args.output.open("x",encoding="utf-8",newline="\n") as out:
    json.dump(result,out,indent=2,allow_nan=False)
    out.write("\n")
