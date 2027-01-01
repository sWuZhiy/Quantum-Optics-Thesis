"""Verify the FT-TC crossing archive in a checkout or directly in the Git index.

Run from the repository root. The file inventory comes from the Git index,
so unrelated private, untracked, or abandoned exploratory files are ignored.
This checks provenance and selected invariants. It does not rerun proof code.
"""
import argparse
from collections import Counter
from decimal import Decimal
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
import subprocess
import zlib

RUN = "results/runs/2027-01-02-ft-tc-crossing"
BASE = "a45f41dfe9b1105a43522dcf8dd4f56da04bcb69"


def check(ok, why):
    if not ok:
        raise ValueError(why)


class Files:
    def __init__(self, index):
        names = subprocess.check_output(["git","ls-files","--stage","-z"]).split(b"\0")
        self.files = {}
        for line in names:
            if not line:
                continue
            head, name = line.split(b"\t",1)
            _, sha, stage = head.split()
            check(stage == b"0", "Unmerged file")
            self.files[name.decode("utf-8")] = sha
        self.digests = {}
        self.batch = (subprocess.Popen(["git","cat-file","--batch"],
                      stdin=subprocess.PIPE, stdout=subprocess.PIPE) if index else None)

    def close(self):
        if self.batch:
            self.batch.stdin.close()
            self.batch.stdout.close()
            check(self.batch.wait()==0, "cat-file")

    def raw(self, name):
        check(name in self.files, "Untracked input: " + name)
        if not self.batch:
            return Path(name).read_bytes()
        b = self.batch
        obj = self.files[name]
        b.stdin.write(obj + b"\n")
        b.stdin.flush()
        ident, kind, size = b.stdout.readline().split()
        check((ident,kind)==(obj,b"blob"), name)
        data = b.stdout.read(int(size))
        check(len(data)==int(size) and b.stdout.read(1)==b"\n", name)
        return data

    def verify(self, name, expected):
        if name not in self.digests:
            self.digests[name] = sha256(self.raw(name)).hexdigest()
        check(self.digests[name]==expected, f"Hash mismatch: {name}")


def inspect_record(files, name):
    data = files.raw(name)
    zipped = name.endswith(".json.gz")
    v = json.loads(gzip.decompress(data) if zipped else data)
    check(isinstance(v,dict) and v["base"]==BASE, name)
    if not zipped and not name.endswith("/status.json") and "figure" not in v:
        check(v["passed"] is True, name)
    for k, h in v["hashes"].items():
        if name.startswith(RUN+"/single/nodes/") and k.startswith("weak-"):
            k = RUN+"/moments/traces/"+k
        elif name.startswith(RUN+"/single/nodes/") and "/" not in k:
            k = "code/src/ft_tc_"+k+".py"
        files.verify(k,h)
    if "figure" in v:
        files.verify(str(PurePosixPath(name).with_name(v["figure"])), v["sha256"])
    if name.endswith("/record.json"):
        folder = str(PurePosixPath(name).parent)+"/"
        if "payload" in v:
            files.verify(folder+"table.npz", v["payload"])
        else:
            key = "packed" if "packed" in v else "compressed"
            payload = folder+("powers.z" if key=="packed" else "minors.z")
            files.verify(payload, v[key])
            check(sha256(zlib.decompress(files.raw(payload))).hexdigest()==v["raw"], payload)
    return v


def decimal_pair(x):
    a,b = map(Decimal,x)
    check(a<=b, "inverted interval")
    return a,b


def invariants(files):
    def get(name):
        return json.loads(files.raw(f"{RUN}/{name}.json"))

    curves = get("comparison/curves")
    for key, sign in (("chain",1),("spin_one",-1),("four",-1)):
        row = curves[key]
        for k in ("B_first","heat_quadratic"):
            check(all(sign*x>0 for x in decimal_pair(row[k])), key+" "+k)
    counts = get("comparison/count")
    for key, n in (("one",4),("four",3)):
        check([r["count"] for r in counts[key]]==[n,n], key)
    for i,(band,pro) in enumerate(zip(get("roots/roots")["bands"],
                                        get("levels/profile")["bands"],strict=True)):
        section = band["sections"][1]
        a,b = section["entry"],section["exit"]
        for point, sign in ((a,1),(b,-1)):
            q = decimal_pair(point["Q"])
            check(all(x*sign>0 for x in q) if i==0 else q==(0,0), "heat orientation")
        t = decimal_pair(a["T"])[1]
        check(len(pro["points"])==31, "profile")
        for p in pro["points"]:
            check(Decimal(p["T"])>t and decimal_pair(p["D"])[1]<0
                  and decimal_pair(p["P"])[0]>0, "ordered profile")
            t = Decimal(p["T"])
        check(t<decimal_pair(b["T"])[0], "last temperature")
    rows = get("readout/family")["cells"]
    check(rows[0]["a"][0]=="0" and rows[-1]["a"][1]=="0.75"
          and all(u["a"][1]==v["a"][0] for u,v in zip(rows,rows[1:])), "coverage")
    check(Fraction(rows[-1]["p"][0])>Fraction(256,100), "small-B overlap")
    w = get("readout/limit")["tail"]["intervals"]
    check(100*Fraction(w[0][1])*Fraction(w[2][1])<339*Fraction(w[1][0])**2,
          "tail Binder margin")
    ids = set()
    for j in range(6):
        d = get(f"readout/integer/results/{j}/proof")
        check(d["total"]==len(rows) and d["job"]==j, "integer cover")
        for i,r,s,t in d["margins_in_1e_16"]:
            check(i%6==j and i not in ids and min(r,s,t)>0, "integer signs")
            ids.add(i)
    check(ids==set(range(len(rows))), "incomplete cover")
    rounded = get("quadrature/rounded")["rows"]
    for row in rounded:
        for k in ("cold","hot"):
            sign = 1 if k=="hot" or row["N"]==150 else -1
            check(all(x*sign>0 for x in decimal_pair(row[k]["proof"]["U"])), "finite sign")
    plan = get("strip/design")
    low = plan["absolute"]["0.3985"]["last"]
    check(decimal_pair(low["delta"])[1]<decimal_pair(plan["relative"][".90"]["delta"])[0],
          "design thresholds")
    win = get("quadrature/window")
    cells = [r[:2] for r in win["cold"]] + [r["T"] for r in win["warm"]]
    check(cells[0][0]=="0.16" and cells[-1][1]=="0.214" and
          all(Decimal(a)<Decimal(b) for a,b in cells) and
          all(u[1]==v[0] for u,v in zip(cells,cells[1:])), "temperature coverage")
    check(all(Decimal(r[2])>0 for r in win["cold"]) and
          all(decimal_pair(r[k])[1]<0 for r in win["warm"]
              for k in ("static_slope","dynamic_slope")), "quartic projection signs")
    check(decimal_pair(win["critical"])[1]<decimal_pair(win["static"])[0],
          "ordered Binder and static zeros")
    signs = {r["T"][0]:r for r in win["rows"]}
    for t in ("0.19","0.2"):
        check(decimal_pair(signs[t]["U"])[0]>0>decimal_pair(signs[t]["coefficient"])[1],
              "opposite finite and asymptotic signs")
    fine = get("quadrature/refine")["rows"]
    check([r["T"][0] for r in fine]==["0.176","0.18","0.1805"] and
          all(r["N"]==750 and r["g"][0]=="0.427" and r["delta"][0]=="0.04482"
              for r in fine) and decimal_pair(fine[0]["proof"]["U"])[1]<0<
          decimal_pair(fine[-1]["proof"]["U"])[0], "finite-ring zero bracket")
    num = get("numerical/summary")
    check(not num["pilot_only"] and len(num["fixed"])==28 and len(num["curves"])==2,
          "unfinished survey")
    ext = get("numerical/extended")
    for ref,item in zip(num["fixed"],ext["rows"],strict=True):
        check(all(ref[k]==item[k] for k in ("n","T","L","slices","task","index"))
              and ref["moments"][2]==item["previous_U"], "cutoff row references")
        check(all(d["lost_after"]<1.e-13 for d in item["centroid"]),
              "post-extension grid loss")


def run(files):
    counts = Counter()
    for name in sorted(files.files):
        if name.startswith(RUN+"/") and name.endswith((".json",".json.gz")):
            try:
                inspect_record(files,name)
            except Exception as e:
                raise ValueError(f"Inspect {name}: {e}") from e
            counts[name.split("/")[3]] += 1
    invariants(files)
    print("verified",sum(counts.values()),"records and",len(files.digests),"distinct hashes")
    print(dict(counts))


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--index", action="store_true", help="Read exact staged blobs even on Windows")
    fs = Files(cli.parse_args().index)
    try:
        run(fs)
    finally:
        fs.close()
