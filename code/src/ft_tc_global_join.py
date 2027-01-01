"""Join the FT-TC near-field, far-field and sign certificates.

This audits provenance, coverage and the final inequalities. It re-runs the
small-field Cauchy tests and local coefficients; it does not regenerate the
trace coefficients, the Taylor tiles, or the full-field Schur estimates.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

from ft_tc_enclosure import I, S, fmt, quartic_box, scaled
from ft_tc_global_report import jobs
from ft_tc_pair_trace import trace_disk
from ft_tc_pocket_numeric import DELTAS, TEMP, annulus_bound, bracket, need
from ft_tc_sextic_box import sextic_box


ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT/"results"/"runs"
HERE = RUNS/"2027-01-01-ft-tc-global"
OLD = RUNS/"2027-01-01-ft-tc-enclosure"


def box(pair):
    lo, hi = map(scaled, pair)
    return I(lo, hi)


def point(s):
    return I(scaled(s))


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digest(path):
    return sha(path.read_bytes())


def load(path, tag, count):
    doc = json.loads(path.read_bytes())
    need((doc["seed"],doc["J"],doc["omega"])==(None,"-0.2","1"), "model changed")
    if "scale" in doc:
        need(int(doc["scale"])==S, "interval scale")
    need(len(doc[tag])==count, "incomplete provenance")
    for rel, expected in doc[tag].items():
        f = (ROOT/"code/src" if tag=="source" else ROOT)/rel
        need(f.resolve().is_relative_to(ROOT), "source outside project")
        raw = f.read_bytes()
        lf = raw.replace(b"\r\n", b"\n")
        need(expected in (sha(raw),sha(lf),sha(lf.replace(b"\n",b"\r\n"))),
             "source or data drift: "+rel)
    return doc


def outer(row):
    """Check a contiguous chain from h0^2 to at least (4a)^(-2)."""
    a = -box(row["local"]["a2"])
    p = box(row["local"]["a4"])
    v = box(row["local"]["a6"])
    mode = row["mode"]
    need(a.lo>0 and row["g_local"]==(1/(4*a.sqrt())).pair(), "normal threshold")
    if mode=="root":
        need(p.sign()==0 and v.lo>0, "root coefficients")
    if mode=="positive":
        need(p.lo>0, "positive control")
    if mode=="outside":
        need(p.hi<0, "negative core")
    if mode=="nonnegative":
        need(p.hi>=0, "empty conditional test")
    h0=point(row["h0"])
    end=(h0*h0).lo
    counts=Counter()
    for tile in row["tiles"]:
        x=box(tile["x"])
        need(x.lo==end<x.hi, "field gap or overlap")
        method, lower=tile["method"],tile["lower"]
        if method=="schur":
            need(set(lower)=={"W","shift","trace","det"} and
                 min(map(scaled,lower.values()))>0, "failed Schur inequality")
        else:
            need(method=="periodic" and scaled(lower)>0, "failed periodic inequality")
        counts[method]+=1
        end=x.hi
    need(end==scaled(row["x_end"])<=2*S and 16*a.lo*a.lo*end>=S**3,
         "uncovered far-field cutoff")
    return counts


def stages(stage):
    runs=[load(HERE/prefix/(stage+".json"),"sha256",7) for prefix in ("","repeat")]
    contract=list(jobs(stage))
    counts=Counter()
    summaries=[]
    for run,degree in zip(runs,(40,46),strict=True):
        need(run["stage"]==stage and run["degree"]==degree, "wrong repeat")
        tally=Counter()
        for row,job in zip(run["rows"],contract,strict=True):
            label,t,d,mode,h=job
            need(row["source_label"]==label and row["T"]==box(t).pair()
                 and row["delta"]==box(d).pair() and row["mode"]==mode
                 and row["degree"]==degree and row["h0"]==h, "wrong target")
            tally.update(outer(row))
        summaries.append(dict(degree=degree,tiles=dict(tally)))
    rows=runs[0]["rows"]
    need(len(rows)=={"continuous":32,"touch":19}[stage], "incomplete run")
    for r,other in zip(rows,runs[1]["rows"],strict=True):
        need(r==dict(other,degree=r["degree"],tiles=r["tiles"]), "repeat drift")
        counts[r["mode"]]+=1
        coeff=sextic_box(box(r["T"]),box(r["delta"]))
        need(r["local"]=={k:v.pair() for k,v in coeff.items()}, "wrong local box")
    return rows,dict(counts=dict(counts),runs=summaries)


def widths(cert, rows):
    """If a4 is negative between the only two roots and neither root is
    first order, that open interval is the entire connected component."""
    records=[]
    total=0
    for key in ("lines","verticals","low","pocket"):
        for line in cert[key]:
            var=line["variable"]
            fixed="T" if var=="delta" else "delta"
            need(var in ("T","delta"), "wrong sign axis")

            def sign(z):
                t,d=(z,line[fixed]) if var=="T" else (line[fixed],z)
                return quartic_box(point(t),point(d)).v.sign()

            edge,last=line["span"]
            s=sign(edge)
            need(s==line["left"]!=0, "initial sign")
            roots=[]
            for tile in line["tiles"]:
                left,right=tile["span"]
                need(scaled(left)==scaled(edge)<scaled(right), "sign coverage")
                if tile["method"]=="Taylor":
                    need(box(tile["range"]).sign()==tile["sign"]==s, "sign drift")
                else:
                    ds=box(tile["derivative"]).sign()
                    need(tile["method"]=="monotone" and ds and tile["left"]==s,
                         "no strict monotonicity")
                    if "root" in tile:
                        u,v=tile["root"]
                        need(scaled(left)<=scaled(u)<scaled(v)<=scaled(right),
                             "root outside tile")
                        need(ds==-s==sign(v) and sign(u)==s,"wrong crossing")
                        roots.append((tile["root"],ds))
                        s=ds
                    need(s==tile["right"], "monotone endpoint")
                edge=right
            need(edge==last and s==line["right"]==sign(last), "final sign")
            for (bounds,ds),root in zip(roots,line["roots"],strict=True):
                need(bounds==root["bracket"] and ds==root["orientation"], "root list")
                targets=[r for r in rows if r["source_label"]==key and r[var]==bounds
                         and r[fixed]==[line[fixed]]*2 and r["mode"]=="root"]
                need(len(targets)==1 and root["local"]==dict(targets[0]["local"],
                     g_local=targets[0]["g_local"]), "unmatched root")
                total+=1
            if [ds for _,ds in roots]==[-1,1]:
                l,r=(box(bounds) for bounds,_ in roots)
                need(l.hi<r.lo and (r-l).pair()==line["width"], "invalid width")
                records.append({fixed:line[fixed],"axis":var,"left":l.pair(),
                                "right":r.pair(),"width":(r-l).pair()})
    need(total==27 and len(records)==11, "root or component count")
    return records


def check_folds(cert, rows):
    result={}
    for name in ("peak","touch"):
        src=cert["folds"][name]
        row,=[r for r in rows if r["source_label"]==name]
        area,=[r for r in rows if r["source_label"]==name+"-area"]
        for k in ("T","delta"):
            p,z=box(area[k]),box(src[k])
            need(row[k]==src[k] and p.lo<z.lo<z.hi<p.hi, "fold containment")
        need(src["local"]==dict(row["local"],g_local=row["g_local"]), "fold local")
        need(box(src["second"]).lo>0 and box(src["normal_partial"]).sign()==
             (-1 if name=="peak" else 1), "fold derivatives")
        l,r=map(box,src["tangent_faces"])
        need(l.hi<0<r.lo and box(src["negative_witness"]).hi<0<
             box(src["upper_face_support"]).lo, "fold witnesses")
        result[name]={k:row[k] for k in ("T","delta","g_local")}
    return result


def small(row, outside, old):
    t,d=point(row["T"]),point(row["delta"])
    need(row["degree"]==6 and row["stop"]==320 and row["T"]==fmt(scaled(TEMP)),
         "small-field settings")
    need(outside["T"]==[row["T"]]*2 and outside["delta"]==[row["delta"]]*2,
         "field join at different parameters")
    c=[box(pair) for pair in row["coefficients_R"]]
    need(len(c)==6 and outside["local"]==row["independent"],"local cross-check")
    for v,key in zip(c[:3],("a2","a4","a6"),strict=True):
        need((v+box(row["independent"][key])).sign()==0, "coefficient mismatch")
    r,z,margin,_,_=trace_disk(t,d)
    bound=t*(z+z*z/(2*(1-z)))
    need([row[k] for k in ("radius","circle","margin","bound")]==
         list(map(fmt,(r.lo,z.lo,margin.lo,bound.hi))), "Cauchy inputs")
    coarse=bracket(c[:5],point(".03"),r*r,bound)
    fine=bracket(c,point(".05"),r*r,bound)
    need(row["coarse"]==coarse and row["fine"]==fine, "small-field replay")
    for key in ("x","gain","g","h","depth","jump"):
        p,a=box(coarse[key]),box(fine[key])
        need(0<p.lo<=a.lo<=a.hi<=p.hi, "incompatible nested bounds")
    h=box(row["annulus"]["h"])
    need(0<scaled(outside["h0"])<=h.hi and h.lo==scaled(fine["cutoff"])<h.hi
         and row["annulus"]==annulus_bound(c,I(h.lo),I(h.hi),r*r,bound),"field join gap")
    need((box(fine["g_local"])-box(outside["g_local"])).sign()==0,"threshold mismatch")
    for key in ("gain","depth","jump"):
        need(box(fine[key]).lo>=scaled(old[key+"_lower"])>0, "old witness conflict")
    return dict(T=row["T"],delta=row["delta"],outer_h0=outside["h0"],
                small_h_end=fmt(h.hi),outer_x_end=outside["x_end"],
                **{k:fine[k] for k in ("h","g","jump","depth","g_local")})


def evaluate():
    cert=load(OLD/"certificate.json","source",3)
    prior=load(OLD/"pair-jump.json","hashes",5)
    pocket=load(HERE/"pocket.json","hashes",7)
    first,high=stages("continuous")
    second,low=stages("touch")
    rows=first+second
    widths_out=widths(cert,rows)
    folds=check_folds(cert,rows)
    joined=[]
    need(len(pocket["rows"])==4,"missing small-field results")
    for delta in DELTAS:
        dd=fmt(scaled(delta))
        r,=[r for r in pocket["rows"] if r["delta"]==dd]
        outside,=[f for f in second if f["mode"]=="outside" and f["delta"]==[dd]*2]
        old,=[z for z in prior["rows"] if z["T"]==r["T"] and z["delta"]==dd]
        left,right=next((box(w["left"]),box(w["right"])) for w in widths_out
                        if w.get("delta")==dd)
        need(left.hi<scaled(r["T"])<right.lo,"not inside negative component")
        joined.append(small(r,outside,old))
    paths=[Path(__file__).resolve(),OLD/"certificate.json",OLD/"pair-jump.json",HERE/"pocket.json"]
    paths.extend(HERE/p/(k+".json") for p in ("","repeat") for k in ("continuous","touch"))
    return dict(seed=None,J="-0.2",omega="1",base=subprocess.check_output(
                ["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                hashes={p.relative_to(ROOT).as_posix():digest(p) for p in paths},
                continuous=high,touch=low,folds=folds,widths=widths_out,joined=joined,
                conditional_areas=[{k:r[k] for k in ("source_label","T","delta")}
                                   for r in rows if r["mode"]=="nonnegative"])


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",required=True,type=Path)
    out=ap.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    result=evaluate()
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(result,stream,allow_nan=False,indent=2)
        stream.write("\n")
    print(result["continuous"],result["touch"],len(result["widths"]),len(result["joined"]))
