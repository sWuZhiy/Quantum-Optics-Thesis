"""Finite-h direct diagonalization audit. No small-field series, no Schur complement."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import subprocess

for var in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
HERE = ROOT/"results/runs/2027-01-01-ft-tc-upper"


def log_trace(n,t,d,h):
    """All 2**n states in the z basis. Bond sum includes the closing bond."""
    idx = np.arange(1<<n)
    spins = 2*((idx[:,None]>>np.arange(n))&1)-1
    diag = np.sum(spins*(.5*d-.2*np.roll(spins,1,axis=1)),axis=1)
    mat = np.diag(diag)
    for site in range(n):
        mat[idx,idx^(1<<site)] = h/2
    vals = -np.linalg.eigvalsh(mat)/t
    return float(vals[0]+np.log(np.sum(np.exp(vals-vals[0]))))


def zero_pressure(t,d):
    u,v,w = math.exp((.2+d/2)/t), math.exp((.2-d/2)/t), math.exp(-.2/t)
    return math.log((u+v+math.hypot(u-v,2*w))/2)


def probe(t,d,g,h):
    # The infinite-chain log Perron eigenvalue lies between log(Zn/Zn-1)
    # and log(Zn)/n. Binary floating point is only a numerical diagnostic.
    c = h*h/(16*g*g)+t*zero_pressure(t,d)
    z = {n:log_trace(n,t,d,h) for n in range(3,10)}
    seq = []
    for n in range(4,10):
        low,high = c-t*z[n]/n, c-t*(z[n]-z[n-1])
        if low>high+1e-12 or (seq and (low<seq[-1]["lo"]-1e-12 or high>seq[-1]["hi"]+1e-12)):
            raise ArithmeticError("inconsistent ring sequence")
        seq.append(dict(n=n,lo=low,hi=high))
    if high < -1e-12:
        raise ArithmeticError("contradiction with full-field result")
    return dict(h=h,trace_logs=z,sequence=seq,positive=low>1e-12)


def evaluate():
    sections = HERE/"sections.json"
    independent = HERE/"independent.json"
    cases = [(float(r["T"][0]),float(r["delta"]),float(r["g"][0]),"rounded-root")
             for r in json.loads(sections.read_bytes())["rows"]]
    for r in json.loads(independent.read_bytes())["controls"]:
        if float(r["delta"])>.4:
            a = float(r["ring"]["coefficients_R"][0])
            cases.append((float(r["T"]),float(r["delta"]),1/(4*math.sqrt(a)),"control"))
    rows = []
    for t,d,g,label in cases:
        checks = [probe(t,d,g,h) for h in (.05,.1,.2,.3,.4,.6,.8,1.,1.2)]
        rows.append(dict(T=t,delta=d,g=g,kind=label,checks=checks))
        print(d,sum(r["positive"] for r in checks),len(checks),flush=True)
    files = [Path(__file__).resolve(),sections,independent]
    return dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                hashes={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in files},seed=None,J="-0.2",omega="1",python=platform.python_version(),
                numpy=np.__version__,scope="finite-field pointwise float64 diagnostics only",rows=rows)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    target = ap.parse_args().output
    if target.exists():
        raise FileExistsError(target)
    data = evaluate()
    target.parent.mkdir(parents=True,exist_ok=True)
    with target.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(data,stream,indent=2,allow_nan=False)
        stream.write("\n")
