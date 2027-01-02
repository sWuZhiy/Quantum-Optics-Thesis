"""A simple field zero and uniform low-T bound for each of two finite ring pressures."""
import argparse
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

from ft_tc_upper_join import verified
from ft_tc_threshold_gas_spectrum import (source, RUN, REF_H, REF_D, F, write,
                                          demand, symmetric)
from ft_tc_threshold_gas_zero import RADIUS, HRAD, ERROR, COST, exact_pair, global_zero
from ft_tc_threshold_gas_peak import CODE_PEAK, TMAX, BUDGET, thermal, ln, ONE
from ft_tc_enclosure import I, S
from ft_tc_strong_cold import interval


CODE_TURN = CODE_PEAK+("threshold_gas_turn",)
TURNS = {
    10: (".1478737",".1478738",".147873780412612"),
    12: (".1476959",".147696",".147695939025430")
}
STEP = F("1e-15")
F_ERR = F("1e-26")


def ball(q,r=0):
    return I(interval(q-r).lo,interval(q+r).hi)


def derivatives(block,d,h0,third):
    """Stationary witness and difference quotients in a gapped rectangle."""
    h = h0
    for it in range(4):
        q = exact_pair(block,d,h)
        if it<3:
            h = F(round((h-q["F"]/q["fp"])*10**32),10**32)
    p = exact_pair(block,d,h+STEP)
    r = exact_pair(block,d+STEP,h)
    demand(F(".6541")<h<F(".6543") and abs(q["F"])<F_ERR and
           F("-.028")<q["fp"]<F("-.027"),"stationary slope")
    demand(F(".521")<q["gap"]<F(".523") and F(".1165")<q["P"]<F(".117") and
           F(".077")<q["kappa"]<F(".078") and abs(q["B"])<F("1e-12"),"turn shape")
    # Covers both stencils and the entire local optimization box.
    n = block.n
    lower = third-n*((abs(h-REF_H)+RADIUS)/2+abs(d-REF_D)+F("1e-7"))
    demand(lower-q["first"]-n*(RADIUS/2+F("1e-7"))>F(".041"),"spectral isolation")
    demand(all(x["first"]<lower-F(".04") and x["gap"]>F(".5") for x in (p,r)),"stencils")
    dp = (r["P"]-q["P"])/STEP
    fd = (r["F"]-q["F"])/STEP
    gh = -2*q["B"]/h
    ghh = (-2*p["B"]/(h+STEP)-gh)/STEP
    ghd = (-2*r["B"]/h-gh)/STEP
    return dict(**q,h=h,d=d,third_lower=lower,dp=dp,fd=fd,gh=gh,ghh=ghh,ghd=ghd)


def slope(q,width,window):
    """All partial derivatives use h, not x=h^2. width bounds |d-d_ref|."""
    demand(0<width<=F("1e-7") and HRAD<window<=RADIUS,"box width")
    dist = width+window
    fh = ball(q["fp"],F_ERR+2000*dist)
    fd = ball(q["fd"],2*F_ERR/STEP+1000*STEP+2000*dist)
    demand(-31*S//1000<fh.lo<=fh.hi<-24*S//1000,"F_h sign")
    hp = -fd/fh
    demand(-7*S//10<hp.lo<=hp.hi<0,"h continuation")
    # Improve the radius along the branch by integrating the implicit derivative.
    reach = HRAD+F(".7")*width
    demand(reach<window,"branch width")
    dist = width+reach
    h = ball(q["h"],reach)
    gh = ball(q["gh"],F_ERR+3600*dist)
    err = 2*F_ERR/STEP+1_620_000*STEP+3_240_000*dist
    ghh = ball(q["ghh"],err)
    ghd = ball(q["ghd"],err)
    bp = -(hp*gh+h*(ghd+ghh*hp))/2
    demand(S<bp.lo<=bp.hi<21*S//10,"B monotonicity")
    return dict(F_h=fh,F_d=fd,h_prime=hp,Gamma_h=gh,Gamma_hh=ghh,Gamma_hd=ghd,B_prime=bp)


def outside(block,q,ends):
    """Affine price in d from a common h trial. E0(d) is concave."""
    h,c = q["h"],q["d"]
    dp_err = 2*F_ERR/STEP+15*STEP
    cells = []
    for d in ends:
        # Floor the tangent, with room for its uncertainty at either endpoint.
        value = (q["P"]+(d-c)*q["dp"]-F_ERR-abs(d-c)*dp_err)/h**2
        m = F(int(value*10**17)-1,10**17)
        demand(value>m+2*COST and m>F(".25"),"affine price margin")
        cells.append(dict(d=str(d),price=str(m),cover=global_zero(block,d,h,m)))
    return cells


def as_pairs(x):
    return {k:v.pair() for k,v in x.items()}


def turn(n,spec,rows):
    left,right,guess = map(F,TURNS[n])
    ends = [left,right]
    low,high = (next(x for x in rows if x["n"]==n and F(x["delta"])==d) for d in ends)
    demand(F(low["B"])<-ERROR and F(high["B"])>ERROR,"turn bracket")
    block = symmetric(n)
    third = F(spec["reference"]["energy"])
    demand(spec["reference"]["n"]==n and F(spec["uniform"]["gap"])>F(".25"),"spectrum")
    q = derivatives(block,guess,F(low["h"]),third)
    width = max(guess-left,right-guess)
    demand(left<guess<right,"reference in range")
    proof = outside(block,q,ends)
    broad = slope(q,width,RADIUS)
    # Newton proposes a sharper nominal center. The subsequent bounds use only
    # exact residuals and the already proven positive slope on the whole interval.
    hp = -q["fd"]/q["fp"]
    bp = -(hp*q["gh"]+q["h"]*(q["ghd"]+q["ghh"]*hp))/2
    c = F(round((guess-q["B"]/bp)*10**22),10**22)
    near = derivatives(block,c,q["h"],third)
    demand(left<c<right and abs(c-guess)<F("1e-12") and
           abs(near["h"]-q["h"])<F("1e-8"),"near root on same branch")
    root = interval(c)-ball(near["B"],ERROR)/broad["B_prime"]
    demand(c-F("1e-17")<F(root.lo,S)<=F(root.hi,S)<c+F("1e-17"),"root residual")
    narrow = slope(near,F("1e-17"),F("1e-16"))
    root = interval(c)-ball(near["B"],ERROR)/narrow["B_prime"]
    # kappa=-h*F_h/(2P), |partial kappa|<1e4 on the branch. Include both variables.
    kc = ball(near["kappa"],F("3e-13"))
    gc = ball(near["gap"],F("1e-15"))
    hc = ball(near["h"],F("1e-17"))
    coeff = gc*(1-kc)/(narrow["B_prime"]*ln(10*ONE))
    demand(left<F(root.lo,S)<=F(root.hi,S)<right and coeff.lo>0,"turn constants")
    return dict(n=n,domain=list(TURNS[n][:2]),reference=str(guess),h_ref=str(q["h"]),
                cost=proof,E2_lower=str(q["third_lower"]),B_ref=str(q["B"]),
                bounds=as_pairs(broad),refined=str(c),B_refined=str(near["B"]),
                delta_c=root.pair(),h_c=hc.pair(),kappa_c=kc.pair(),gap_c=gc.pair(),
                local=as_pairs(narrow),log10_slope=coeff.pair())


def run(spectrum,zero):
    info = source(CODE_TURN,[spectrum,zero])
    doc,base = verified(spectrum),verified(zero)
    demand(doc["passed"] and base["passed"] and F(doc["h"])==REF_H and
           F(doc["delta"])==REF_D and F(base["shape_err"])==ERROR,"inputs")
    rows = []
    for n,spec in zip(TURNS,doc["rings"],strict=True):
        x = turn(n,spec,base["rows"])
        print(n,"root",x["delta_c"],"slope",x["bounds"]["B_prime"],flush=True)
        rows.append(x)
    cap = thermal()
    demand(F(".04")>4*TMAX and BUDGET<F(".001")*TMAX,"cubic envelope")
    demand(info==source(CODE_TURN,[spectrum,zero]),"source drift")
    return dict(**info,passed=True,step=str(STEP),bounds=cap,rows=rows,
                scope="Simple zeros for the global finite spin ring optimizer and its cold peak. Fixed n only.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectrum",type=Path,default=RUN/"spectrum.json")
    parser.add_argument("--zero",type=Path,default=RUN/"zero.json")
    parser.add_argument("--output",required=True,type=Path)
    args = parser.parse_args()
    write(args.output,run(args.spectrum,args.zero))
