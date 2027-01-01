"""Direct tenth and eleventh rings for the new d=.398 endpoint."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from math import factorial
import os
from pathlib import Path
import platform
import time

from ft_tc_deep_trace import graph, check, S

BASE = "a45f41dfe9b1105a43522dcf8dd4f56da04bcb69"
LABEL = "0.398"
DEPTH = 450
ORDER = 9
DEN = 1000
MODULES = ("crossing_strip_low_trace","deep_trace")


def now():
    return datetime.now(timezone.utc).isoformat()


def hashes():
    return {"code/src/"+name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
            for name in ("ft_tc_"+m+".py" for m in MODULES)}


def advance(v,rows):
    y = [u*v[i]+500*(v[a]+v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[h]+v[j]+v[k]+v[l]+v[m])
         for i,(u,a,b,c,d,e,f,g,h,j,k,l,m) in enumerate(rows)]
    y.append(0)
    return y


def calculate(n):
    check(n in (10,11) and 2**113*100**451*S<factorial(451),"tail")
    rows,diag = graph(n,ORDER,7960)
    check(all(row[0]%40==0 for row in rows),"integer energy rescaling")
    rows = [(row[0]//40,*row[1:]) for row in rows]
    check(20*(64*max(abs(row[0]) for row in rows)+n*DEN)<=64*DEN*100,"row bound")
    v = [0]*(len(rows)+1)
    for i,_ in diag:
        v[i] = 1
    den,vals = 1,[]
    start = time.perf_counter()
    for j in range(DEPTH+1):
        if j:
            v = advance(v,rows)
            den *= DEN
        row = []
        for k in range(ORDER+1):
            a = S*sum(v[i+k]*w for i,w in diag)
            row.append([a//den,-(-a//den)])
        vals.append(row)
        if j%10==0:
            print(n,j,DEPTH,round(time.perf_counter()-start,2),flush=True)
    return dict(n=n,rows=len(rows),values=vals)


def run(folder):
    folder.mkdir(exist_ok=True,parents=True)
    status,out = folder/"status.json",folder/"trace.json"
    if status.exists() or out.exists():
        raise FileExistsError(folder)
    meta = dict(base=BASE,python=platform.python_version(),seed=None,J="-0.2",omega="1",
        delta=LABEL,degree=DEPTH,order=ORDER,scale=S,den=DEN,hashes=hashes())
    state = dict(**meta,pid=os.getpid(),start=now(),phase="running",complete=0,exit=None)
    def save():
        status.write_text(json.dumps(state,indent=2)+"\n",encoding="ascii",newline="\n")
    save()
    try:
        rings = []
        for n in (10,11):
            rings.append(calculate(n))
            state["complete"] = n-9
            save()
        check(meta["hashes"]==hashes(),"source drift")
        data = dict(**meta,rings=rings,passed=True)
        with out.open("x",encoding="ascii",newline="\n") as f:
            json.dump(data,f,separators=(",",":"))
            f.write("\n")
        state.update(phase="complete",end=now(),exit=0,
                     sha256=hashlib.sha256(out.read_bytes()).hexdigest())
    except BaseException:
        state.update(phase="failed",end=now(),exit=1)
        raise
    finally:
        save()


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    run(cli.parse_args().output)
