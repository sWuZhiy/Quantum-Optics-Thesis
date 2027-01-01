"""Fixed-temperature size reversal at the rounded controls.

At N=5000 no sign is imposed or used. The aim there is to verify the
decrease in magnitude independently of the N-to-infinity expansion.
"""
import argparse
from pathlib import Path

from ft_tc_crossing_scaling_measure import (
    DEST,SCRIPTS,I,ONE,pt,demand,mid,measure,packed,write,provenance)
from ft_tc_crossing_scaling_blind import audit,OUT as BLIND
from ft_tc_upper_join import verified,box


def bracket(env):
    """General Binder bounds, allowing the enclosure to contain zero."""
    a,b=pt("1.02"),pt("8")
    demand(env.above(a)[0] and env.below(b)[1].hi<0,"ratio limits")
    left,right=a,b
    for high in (True,False):
        lo,hi=a,b
        for _ in range(13):
            t=mid((lo+hi)/2)
            if high:
                if env.below(t)[1].hi<0:
                    hi=t
                else:
                    lo=t
            else:
                if env.above(t)[0]:
                    lo=t
                else:
                    hi=t
        if high:
            right=hi
        else:
            left=lo
    at,test=env.below(right)
    count,margin=env.above(left)
    demand(test.hi<0 and count and margin>0,"bracket")
    return dict(tiles=count,**packed(kurtosis=I(left.lo,right.hi),a=at,below=test,
                 margin=I(margin),U=1-I(left.lo,right.hi)/3))


def merge(fit,U,N):
    v,b=box(fit["hidden_second"]),box(fit["background"])
    f=1+b/v
    inv=3*(1-U*f*f)
    demand(inv.lo>0,"positive scale")
    x=1/inv
    y=v*inv/(2*N)
    def meet(a,b):
        return I(max(a.lo,b.lo),min(a.hi,b.hi))
    return packed(weight=meet(x,box(fit["apparent_weight"])),
                  P=meet(y,box(fit["apparent_P"])))


def run():
    prev=DEST/"rounded.json"
    vals=verified(prev)["rows"]
    fits=[r["fit"] for r in verified(BLIND)["rows"] if r["kind"]=="rounded"]
    joined=[]
    for row,fit in zip(vals,fits,strict=True):
        U=box(row["cold"]["proof"]["U"])
        joined.append(dict(N=row["N"],U=U.pair(),**merge(fit,U,row["N"])))
    extra=[]
    for N,d,cap in ((1500,300,".19"),(5000,400,".13")):
        temps=[]
        for T in (".16",".214"):
            env,meta=measure(N,None,d,64,cap,(".04482",T,".427"))
            proof=bracket(env)
            U=box(proof["U"])
            if T==".16":
                blind=audit(env,meta,pt(".75"))
                meta["blind"]=blind
                joined.append(dict(N=N,U=U.pair(),**merge(blind["fit"],U,N)))
            else:
                demand(U.lo>0,"positive comparison")
            print(N,T,list(map(float,U.pair())),flush=True)
            temps.append(dict(**meta,proof=proof))
        extra.append(dict(N=N,cold=temps[0],hot=temps[1]))
    a,b,c,d,e=[box(r["U"]) for r in joined]
    p=[box(r["P"]) for r in joined]
    demand(a.lo>0>b.hi and c.hi<b.lo and c.hi<d.lo<d.hi<0 and
           e.mag() < -c.hi and p[1].lo>p[2].hi and p[2].lo>p[4].hi,
           "size comparison")
    return dict(passed=True,**provenance((*SCRIPTS,"crossing_scaling_blind",
         "crossing_scaling_turnback"),(BLIND,prev)),cold_summary=joined,rows=extra,
         scope="Fixed Delta=.04482,g=.427,T=.16. P and weight are only the "
               "parameters obtained by fitting moments 2 and 4 after exact "
               "Gaussian variance removal. Only discrete ring sizes are compared.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,default=DEST/"turnback.json")
    path=cli.parse_args().output
    if path.exists():
        raise FileExistsError(path)
    write(path,run())
