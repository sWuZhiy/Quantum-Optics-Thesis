"""Wall energy and polarization in the change of the lowest-pole response."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

from ft_tc_threshold_gas_spectrum import RUN, demand, F, write, source, symmetric
from ft_tc_threshold_gas_zero import exact_pair
from ft_tc_threshold_gas_turn import CODE_TURN, ball, as_pairs
from ft_tc_enclosure import I, S
from ft_tc_upper_join import verified
from ft_tc_scaleup_field_gap import Doublet


CODE_WALL = CODE_TURN+("threshold_gas_wall",)


def box(pair):
    return I(int(F(pair[0])*S),int(F(pair[1])*S))


def certified(row):
    """Compute Gamma_d and Gamma_dd at the certified B zero by symmetric stencils."""
    n = row["n"]
    b = symmetric(n)
    t = F("1e-12")
    d = F(row["delta_c"][0])
    h = F(row["h_c"][0])
    rad = F("1e-16")
    demand(F(row["delta_c"][1])-d+F(row["h_c"][1])-h<rad,"turn bracket")
    p,z,m = [exact_pair(b,d+j*t,h) for j in (1,0,-1)]
    demand(all(x["first"]<F(row["E2_lower"])-F(".04") and x["gap"]>F(".5") for x in (p,z,m)),
           "lowest two levels")
    tol = F("2e-35")
    u = ball((p["gap"]-m["gap"])/(2*t),tol/t+1800*t+3600*rad)
    udd = ball((p["gap"]-2*z["gap"]+m["gap"])/(t*t),
               4*tol/(t*t)+3_240_000*(t/3+rad))
    hp = box(row["local"]["h_prime"])
    hd = box(row["local"]["Gamma_hd"])
    bp = box(row["local"]["B_prime"])
    site = box(row["delta_c"])*u
    wall = box(row["gap_c"])-site
    du = box(row["delta_c"])*(udd+hd*hp)
    dw = 2*bp-du
    demand(du.hi<0<dw.lo,"wall sign")
    return dict(n=n,step=str(t),**as_pairs(dict(up=u,site_energy=site,wall_energy=wall,
                Gamma_dd=udd,d_times_up_prime=du,wall_prime=dw,two_B_prime=2*bp)))


def diagonal(solver,h,d):
    """Independent occupation and bond-count differences from the low vectors."""
    H = diags(solver.b+d*solver.z)-h*solver.flip
    seed = solver.weight*np.exp(-.4*solver.z)*(1+.17*np.cos(np.arange(solver.width)))
    e,v = eigsh(H,k=2,tol=1e-13,v0=seed,which="SA")
    order = np.argsort(e)
    e,v = e[order],v[:,order]
    weights = v[:,1]**2-v[:,0]**2
    u = weights@solver.z
    wall = weights@solver.b
    mu = np.sum(v*(solver.flip@v),axis=0)
    two_B = h*(mu[1]-mu[0])
    gap = e[1]-e[0]
    err = abs(d*u+wall-gap-two_B)
    demand(err<1e-10,"diagonal identity")
    return dict(h=h,delta=d,gap=gap,up=u,site_energy=d*u,wall_energy=wall,two_B=two_B,
                eigen_residual=float(np.linalg.norm(H@v-v*e)),identity_error=err)


def check(n):
    solver = Doublet(n)
    center = solver.threshold()
    d = center["delta"]
    z = diagonal(solver,center["h"],d)
    demand(abs(z["two_B"])<1e-10,"stationary zero")
    slopes = []
    for step in (2e-4,1e-4,5e-5):
        p,m = [diagonal(solver,solver.at_field(k)["h"],k) for k in (d+step,d-step)]
        def derivative(key):
            return (p[key]-m[key])/(2*step)
        du = d*derivative("up")
        dw = derivative("wall_energy")
        two = derivative("two_B")
        slopes.append(dict(step=step,d_times_up_prime=du,wall_prime=dw,two_B_prime=two,
                           closure=abs(two-du-dw),samples=[m,p]))
    demand(slopes[-1]["closure"]<1e-6,"wall derivative")
    return dict(n=n,center=z,slopes=slopes)


def run(path):
    info = source(CODE_WALL,[path])
    turn = verified(path)
    demand(turn["passed"],"turns")
    bounds = [certified(r) for r in turn["rows"]]
    rows = []
    for n in (10,12,14,16,18):
        a = check(n)
        rows.append(a)
        end = a["slopes"][-1]
        print(n,end["d_times_up_prime"],end["wall_prime"],end["closure"],flush=True)
    demand(info==source(CODE_WALL,[path]),"source drift")
    return dict(**info,passed=True,bounds=bounds,rows=rows,
                scope="At B=0 the total derivative of twice B equals wall energy slope plus d times polarization slope.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--turn",type=Path,default=RUN/"turn.json")
    parser.add_argument("--output",required=True,type=Path)
    args = parser.parse_args()
    write(args.output,run(args.turn))
