"""Compare the same finite-width windows for the full Gibbs state at both peaks."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
import scipy

from ft_tc_enclosure import I, S, fmt
from ft_tc_global_report import ROOT, sha, write
from ft_tc_low_axis import restore
from ft_tc_low_photon import density
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, box, provenance
from ft_tc_upper_join import verified


def read(path):
    result = json.loads(path.read_bytes())
    demand(result["passed"] and result["J"]==-.2 and result["omega"]==1,"model")
    for key,h in result["hashes"].items():
        demand(sha(ROOT/key)==h,"hash")
    return result


def mass(rho,n,phi,j):
    z,w = np.polynomial.legendre.leggauss(j)
    centers = np.array([0.,1.,1/math.sqrt(3)])
    grid = phi*(centers[:,None]+.1*z)
    y = density(rho,n,grid.ravel())[0]
    return .1*phi*(y.reshape(grid.shape)@w)


def drift(n,z,row,err):
    """Distance and density uncertainty from rounding g,T plus Fock projection."""
    l = row["levels"]
    demand(l==30 and .125<=row["T"]<=.131 and 0<row["g"]<=.548,"settings")
    temperature = box(z["T"])
    g = box(z["g"])
    demand(temperature.lo>=point(".125").lo and temperature.hi<=point(".131").hi
           and 0<g.lo<=g.hi<=point(".548").hi,"window")
    dt = I((temperature-point(str(row["T"]))).mag())
    dg = I((g-point(str(row["g"]))).mag())
    # log(30*2^n)<11 implies rms surprisal < sqrt(145)<13.
    demand(point("11").exp().lo>l*2**n*S,"entropy bound")
    spread = (13*dt/2+dg*I(S*(l-1)*n).sqrt())/point(".125")
    distance = spread+point(err["trace_distance"])
    photons = spread*(l-1)/n+point(err["photon_density"])
    return distance,photons


def evaluate(row,peak,err):
    n = row["N"]
    phi = row["phi_jump"]
    state = restore(row)
    a = mass(state,n,phi,16)
    b = mass(state,n,phi,32)
    dev = float(max(abs(a-b)))
    demand(dev<1e-14,"quadrature")
    distance,photons = drift(n,peak,row,err)
    # Union of the two short intervals swept by the moving bin endpoints.
    dp = I((box(peak["phi"])-point(str(phi))).mag())
    loc = dp*2*I(S*2*n*(2*row["levels"]-1)).sqrt()
    padding = (distance+loc+point("1e-14")).hi/S
    y = min(b[:2])
    demand(min(b)>padding,"masses")
    ratio = [(y-padding)/(b[2]+padding),(y+padding)/(b[2]-padding)]
    demand(.95<ratio[0] and ratio[1]<1.05,"resolved structure")
    return dict(peak=row["peak"],mass=b.tolist(),quadrature_change=dev,
                trace_error=fmt(distance.hi),number_error=fmt(photons.hi),bin_motion=fmt(loc.hi),
                ratio=float(y/b[2]),ratio_range=ratio)


def run(folder):
    files = [folder/(s+".json") for s in ("refined","fock","photon","axis")]
    peaks,trunc = map(verified,files[:2])
    light,axis = map(read,files[2:])
    demand(peaks["passed"] and trunc["passed"] and trunc["levels"]==30,"source")
    rows = []
    for p in peaks["cases"]:
        label = p["delta"]
        demand(label in ("0.4001","0.4002"),"field")
        for u in trunc["rows"]:
            n = u["N"]
            pts = {z["peak"]:z for z in light["rows"]
                   if z["delta"]==label and z["N"]==n and z["peak"] in ("P","Q")}
            pair, = [z for z in axis["rows"] if z["delta"]==label and z["N"]==n]
            data = [evaluate(pts[k],p[k],u["upper"]) for k in ("P","Q")]
            dif = pair["decomposition"]["Q_minus_P"]
            correction = sum(float(z["number_error"]) for z in data)
            d = pair["trace_distance"]["diagonal"]
            pad = sum(float(z["trace_error"]) for z in data)
            demand(dif>correction and d>pad,"setting overlap")
            rows.append(dict(delta=label,N=n,points=data,minimum_number_difference=dif-correction,
                             trace_range=[d-pad,d+pad]))
    demand(len(rows)==8,"shape")
    names = ("low_resolution","low_photon","low_axis","upper_join","scale_field","global_report",
             "enclosure","open_trace")
    return dict(**provenance(names,files),passed=True,numpy=np.__version__,scipy=scipy.__version__,
                rows=rows,scope="Fock, coordinate and bin errors only. Floating-point ED and quadrature.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data = run(args.input.resolve())
    for row in data["rows"]:
        print(row["delta"],row["N"],row["minimum_number_difference"],
              max(p["ratio_range"][1] for p in row["points"]))
    write(args.output,data)
