"""Final seams and reproducibility audit for the continuous Delta strip."""
import argparse
import json
from pathlib import Path

from ft_tc_crossing_strip_asymmetric import (SOURCES, GRID, TIP, Family, FoldStrip,
    FoldSlope, Signed, LOW, peak, I, S, box, point, fmt, pair, verified, demand,
    contiguous, hashes, digest, section)
from ft_tc_crossing_strip_design import SOURCES as DESIGN
from ft_tc_crossing_strip_join import (BRIDGE, BASE, START, FINISH, MAX_X, extrema,
    check_bridge, provenance, write, scaled)
from ft_tc_crossing_strip_low_peaks import audit as low_audit
from ft_tc_crossing_strip_low_shift import issues
from ft_tc_crossing_strip_fold_loss import (FOLD, upper, intersect, envelope)
from ft_tc_crossing_strip_fold_peaks import audit as fold_audit

CODE = tuple(dict.fromkeys((*SOURCES,*DESIGN,"crossing_strip_summary")))
FILES = """nodes center peaks shift far cold hotaudit join audit
edge-cold edge-peaks edge-far edge-hot edge-shift edge-join order
upper-cold upper-peaks upper-bounds upper-shift upper-join
fold/bounds fold/frost-grid fold/cold fold/peaks fold/loss fold/limit fold/geometry
low-far low-hot low-peaks low-cold low-shift low-direct
fold/joint-tip joint front jacobian design asym/transport""".split()
WORK = {"hot":1344,"edge":256,"upper":256,"fold":256,"low":256,
        "trace":2,"asym":sum(n for n,_ in GRID)}


def intersection(a,b):
    demand(set(a)==set(b),"quantity set")
    return {k:intersect(box(u),box(b[k])).pair() for k,u in a.items()}


def lower(records,base):
    cold,r,x,y,w = [records["low-"+k] for k in ("cold","peaks","far","hot","shift")]
    demand(all(z["delta"]==LOW.pair() for z in (cold,r,x,y,w)) and
           box(cold["T"]).pair()==I(0,START.hi).pair() and
           box(r["T"]).pair()==box(x["T"]).pair()==I(START.lo,FINISH.hi).pair() and
           scaled(r["upper_x"])==scaled(x["x_min"])==MAX_X.lo and
           y["hot_beta"]==["0","16/3"],"lower domains")
    local=low_audit([{k:box(v) for k,v in row.items()} for row in r["cells"]])
    demand(local["sectors"]==r["sectors"] and local["lower"]==r["lower"],"near audit")
    for data in (cold,w):
        contiguous(data["cells"],"delta",LOW.lo,LOW.hi)
    demand(not any(issues(h) for h in w["cells"]+w["endpoints"]) and
           w["derivatives"]==envelope(w["cells"]),"low derivatives")
    price = {k:fmt(min(scaled(v["margins"][k]) for v in cold["cells"])) for k in ("M","P","Q")}
    demand(min(map(scaled,price.values()))>0 and
           min(scaled(v["gain_min"]) for v in cold["cells"])>0,"low witnesses")
    a,b = [z["values"] for z in w["endpoints"]]
    direct=records["low-direct"]
    low=intersection(a,direct["values"])
    low_j=direct["joint"]
    c=records["design"]["at_low"]
    joint={k:intersect(box(low_j[k]),box(c[k+"_joint" if k!="relative" else k])).pair()
           for k in ("T","g","P","Q","relative")}
    anchor=records["order"]["anchors"][0]
    label=fmt(LOW.hi)
    demand(anchor["delta"]==base["delta"]==label,"anchor label")
    prev=extrema(base)
    h=anchor["distances"]
    prev.update(T_star=anchor["crossing"]["T"],g_star=anchor["crossing"]["g"])
    for k in ("T_QS","g_QS","theta_T","theta_g"):
        prev[k]=h[k]
    return dict(first=low,joint=joint,prices=price,join=intersection(prev,b))


def right(records,family):
    anchor=records["upper-shift"]["anchor"]["values"]
    final=records["upper-join"]["order"]["last"]
    d=I(FOLD.lo)
    c,w=Signed(FoldStrip(family,d)),Signed(FoldSlope(family,d))
    p,q=[peak(c,w,k) for k in ("P","Q")]
    t=upper(family,d.lo)
    g=1/(4*c.at(t).val(I(0)).sqrt())
    a=dict(T_P=p["T"],T_Q=q["T"],g_P=p["g"],g_Q=q["g"],
           peak_P=p["P"],peak_Q=q["Q"],T_star=t,g_star=g,
           dT=q["T"]-p["T"],dg=p["g"]-q["g"],
           contrast_P=1-q["P"]/p["P"],contrast_Q=1-p["Q"]/q["Q"])
    b=dict(anchor,T_star=final["T"],g_star=final["g"])
    data=records["fold/peaks"]
    audit=fold_audit([{k:box(v) for k,v in y.items()} for y in data["cells"]])
    demand(audit==data["report"] and
           box(records["fold/cold"]["delta"]).lo==scaled(".4") and
           box(records["fold/cold"]["delta"]).hi==FOLD.hi,"fold domain")
    return intersection(pair(a),b)


def workers(folder):
    out={}
    for key,count in WORK.items():
        path=folder/key
        status=verified(path/"status.json")
        name={"trace":"trace.json","asym":"transport.json"}.get(key,"grid.jsonl.gz")
        demand(status["sha256"]==digest(path/name) and status["scale"]==S and
               status["phase"]=="complete" and status["exit"]==0 and
               status["complete"]==count,"worker "+key)
        out[key]=count
    return out


def asymmetric(folder,family,data):
    src=hashes(folder)
    demand(data["hashes"]==verified(folder/"asym"/"status.json")["hashes"]==src and
           data["grid"]==list(map(list,GRID)) and data["tip"]==TIP.pair(),"transport")
    contiguous(data["panels"],"delta",LOW.lo,TIP.hi)
    rows=[]
    for part in data["panels"]:
        contiguous(part["cells"],"delta",*map(scaled,part["delta"]))
        rows.extend(part["cells"])
    results=envelope([dict(derivatives=z["bounds"]) for z in rows])
    demand(box(results["H1"]).hi<0 and min(box(results[k]).lo for k in ("K","H","A","B"))>0,
           "transport signs")
    # Different sides of the strip. Compare each interval endpoint exactly.
    for i,cell in ((0,rows[0]),(4,rows[-1])):
        actual=section(family,box(cell["delta"]),i,cell["bins"])
        demand(actual==cell,"mixed derivative replay")
    return dict(slabs=len(rows),bins=sum(z["bins"] for z in rows),bounds=results)


def run(folder):
    family=Family(folder)
    files=[folder/(k+".json") for k in FILES]
    extra=[BASE/"peaks9.json",BRIDGE]+[folder/k/"status.json" for k in WORK]
    src=provenance(CODE,files+extra)
    d={k:verified(path) for k,path in zip(FILES,files,strict=True)}
    demand(all(z["passed"] for z in d.values()),"missing verdict")
    active=d["upper-join"]
    fold=d["fold/peaks"]
    demand(active["T"]==active["x"]==fold["T"]==fold["x"]==["0","infinity"] and
           box(active["delta"]).pair()==I(LOW.hi,FOLD.lo).pair() and
           fold["delta"]==FOLD.pair(),"global seams")
    root=fold["tip"]["bounds"]
    band=I(LOW.lo,TIP.hi).pair()
    demand(root["d"]==TIP.pair() and
           all(d[k]["delta"]==band and d[k]["tip"]==root
               for k in ("joint","front","jacobian","design")) and
           all(d[k]["tip"]==root for k in ("fold/loss","fold/limit","fold/geometry",
                                           "fold/joint-tip")) and
           d["asym/transport"]["delta"]==band,"fold seams")
    bridge=check_bridge()
    a,b=map(scaled,json.loads(BRIDGE.read_bytes())["model"]["bounds"][2:])
    demand(a<=LOW.lo and FOLD.hi<=b,"bridge vertical interval")
    low=lower(d,verified(extra[0])["cases"][0])
    high=right(d,family)
    raw=workers(folder)
    transport=asymmetric(folder,family,d["asym/transport"])
    demand(src["hashes"]==provenance(CODE,files+extra)["hashes"],"source drift")
    return dict(**src,passed=True,delta=I(LOW.lo,FOLD.hi).pair(),tip=root,
           T=active["T"],x=active["x"],bridge=bridge,workers=raw,lower=low,
           fold_seam=high,transport=transport,scope="Positive jumps up to the open fold. "
           "Peak order applies to signed and absolute heat. T<=.06 below d=.4 is "
           "controlled by magnitude; no general sign or uniqueness asserted there.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
