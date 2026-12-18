"""Post-scan precision diagnostic for a few fixed h, not an independent model."""
import argparse
from decimal import Decimal as D, localcontext
import json
from pathlib import Path
import platform
import subprocess
import time

from ft_tc_main_slice import sha256, write_json


def decimal_f(T, J, delta, h, M, tol=D("1e-20")):
    """Real symmetric transfer matrix. Apply Kronecker factors as scalar pairs."""
    if T <= 0 or not 2 <= M <= 12 or tol <= 0:
        raise ValueError("expected T>0, M in [2,12], tol>0")
    step = 1/(T*M)
    same, cross = (-J*step).exp(), (J*step).exp()
    u = abs(h)*step/2
    ch, sh = (u.exp()+(-u).exp())/2, (u.exp()-(-u).exp())/2
    dim = 1 << M
    roots = {}
    w = []
    for i in range(dim):
        shifted = ((i << 1) & (dim-1)) | (i >> (M-1))
        flips = (i ^ shifted).bit_count()
        z = M - 2*i.bit_count()
        key = (flips, z)
        if key not in roots:
            weight = (-delta*step*z/2).exp() * ch**(M-flips)
            if flips:
                weight *= sh**flips
            roots[key] = weight.sqrt()
        w.append(roots[key])
    v = w
    for iteration in range(1, 500):
        y = [a*b for a,b in zip(w,v)]
        for k in range(M):
            stride = 1 << k
            for start in range(0, dim, 2*stride):
                for i in range(start,start+stride):
                    a,b = y[i],y[i+stride]
                    y[i],y[i+stride] = same*a+cross*b, cross*a+same*b
        y = [a*b for a,b in zip(w,y)]
        norm = sum(a*a for a in v)
        lam = sum(a*b for a,b in zip(v,y))/norm
        residual = max(abs(b-lam*a) for a,b in zip(v,y))
        if residual <= tol*lam*max(v):
            return -T*lam.ln(), iteration
        v = [a/lam for a in y]
    raise ArithmeticError("decimal transfer did not converge")


def intercept(values):
    """Lagrange interpolation through (1/M^2, delta f_M) at the origin."""
    total = D(0)
    for m, y in values.items():
        for k in values:
            if m != k:
                y = y * (m*m) / (m*m-k*k)
        total += y
    return total


def check(data, cfg, fields):
    T, J, delta = map(lambda x: D(str(x)), data["transfer"]["params"])
    g, omega = D(str(data["center"])), D(str(cfg["omega"]))
    m_range = range(5,13)
    normal = {m: decimal_f(T,J,delta,D(0),m)[0] for m in m_range}
    results = []
    for label, h_in, offset in fields:
        h, off = D(str(h_in)), D(str(offset))
        cost = omega*h*h/(16*(g+off)**2)
        values = {}
        for m in m_range:
            f, steps = decimal_f(T,J,delta,h,m)
            values[m] = {"f": str(f), "df": str(f-normal[m]), "steps": steps}
        estimates = {}
        for lo,hi in ((5,11),(6,12),(5,12)):
            df = intercept({m:D(values[m]["df"]) for m in range(lo,hi+1)})
            estimates[f"{lo}-{hi}"] = str(cost+df)
        results.append(dict(label=label, h=str(h), offset=str(off), values=values,
                            D=estimates, cost=str(cost)))
        print(label,h,estimates["5-12"],flush=True)
    return {"T": str(T), "center": str(g), "f0": {m:str(f) for m,f in normal.items()},
            "results": results}


def precision_fields(data, case, floor):
    """Select actual nonzero probe fields even when h=0 wins at g_local."""
    scan = data["scans"]["fine"]
    if case["center"] == "local":
        if "sextic_fields" in case or case.get("check_residuals"):
            fields = ([("sextic",h,0) for h in case["sextic_fields"]]
                      if "sextic_fields" in case else [("floor", floor, 0)])
            # Include the worst negative residual, if any, at each offset
            # among the three searches. Don't interpret its sign in advance.
            for off in case["offsets"]:
                if off > 0:
                    continue
                candidates = [p for s in data["scans"].values() for r in s["fixed_g"]
                              if r["offset"] == off for p in r["candidates"]
                              if p["h"] > 0 and p["value"] < 0]
                if candidates:
                    p = min(candidates,key=lambda row:row["value"])
                    fields.append(("residual",p["h"],off))
            probe = min(data["probes"],key=lambda row:row["offset"])
            if "unresolved" not in probe:
                fields.append(("nearest_positive",probe["h"],probe["offset"]))
            return fields
        critical = next(x for x in scan["fixed_g"] if x["offset"] == 0)
        micro = [p for p in critical["candidates"] if 0 < p["h"] < floor]
        point = min(micro, key=lambda p:p["value"]) if micro else None
        fields = [("micro",point["h"],0) if point else ("subfloor",floor/4,0),
                  ("floor",floor,0)]
        probe = min((p for p in data["probes"] if p["offset"]>0),key=lambda p:p["offset"])
        if "unresolved" not in probe:
            fields.append(("nearest_positive",probe["h"],probe["offset"]))
    else:
        fields = [("coexistence",scan["equal"]["best"]["h"],0)]
        if case.get("decimal_flanks"):
            fields.extend(("flank",p["h"],p["offset"]) for p in data["probes"]
                          if p["offset"] != 0 and "unresolved" not in p)
    return fields


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    args = parser.parse_args()
    start = time.monotonic()
    status = json.loads((args.run/"status.json").read_text())
    if status["status"] != "complete":
        raise RuntimeError("incomplete source scan")
    for filename, digest in status["sha256"].items():
        if sha256(args.run/filename) != digest:
            raise ValueError("source hash failed")
    out = args.run.parent/"precision.json"
    if out.exists():
        raise FileExistsError(out)
    cfg = status["config"]
    rows = []
    with localcontext() as ctx:
        ctx.prec = 45
        for case in cfg["cases"]:
            data = json.loads((args.run/f"T{case['T']:.6f}.json").read_text())
            fields = precision_fields(data, case, cfg["h_floor"])
            rows.append(check(data,cfg,fields))
    here = Path(__file__).resolve()
    result = {"precision":45, "seed":None, "tol":"1e-20", "python":platform.python_version(),
              "code_version":subprocess.check_output(["git","rev-parse","HEAD"],
                                                      cwd=here.parents[2],text=True).strip(),
              "source_sha256":sha256(here), "scan_status_sha256":sha256(args.run/"status.json"),
              "elapsed_seconds":time.monotonic()-start, "cases":rows}
    write_json(out,result)


if __name__ == "__main__":
    main()
