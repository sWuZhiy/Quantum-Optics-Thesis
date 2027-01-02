"""Independent directed calibration for the two-size comparison."""
import argparse
from pathlib import Path
import numpy as np
from ft_tc_descent_size_low import (MODULES,TRACES,Fredholm,pt,inputs,CUT,ONE,ZERO,box,
                                    upper,lower,value,separation,positive,far,I)
from ft_tc_descent_check import BASE,verified,provenance,demand,write
from ft_tc_descent_check_modes import FILES

COLD = [BASE.parent/"size"/path for path in ("low.json","windows.json")]


def calibrate(row,p0):
    t,d = str(row["T"]),str(row["delta"])
    z = Fredholm(TRACES,d,t,"strong",8,0)
    x = pt(str(row["x"]))
    m0 = pt(".21")
    y = m0-value(z,m0,x)/x
    low = lower(y)-pt("1e-14")
    hi = upper(y)+pt("1e-12")
    m = I(low.lo,hi.hi)
    g = 1/(4*m.sqrt())
    # Use the existing x only as a trial, then enclose *all* coexisting x.
    w = pt(".00016")
    sep = separation(z,low,ZERO,CUT,ZERO)
    bracket = z.bracket(low,CUT)
    cells = [positive(bracket,ZERO,x-w),positive(bracket,x+w,CUT)]
    value_hi = positive(z.bracket(hi,CUT),ZERO,CUT)
    guard = far(z,low)
    co = x+I(-w.hi,w.hi)
    increment = m*co-p0
    sign = increment.sign()
    demand(sign and sign*(row["P"]-row["P0"])>0,"thermal sign")
    diff = g-pt(str(row["g"]))
    err = max(abs(v) for v in map(float,diff.pair()))+1.e-15
    print(d,t,err,sign,flush=True)
    return dict(delta=row["delta"],T=row["T"],g=row["g"],P0=p0.pair(),
                trial=x.pair(),order=m.pair(),coupling=g.pair(),max_offset=err,
                root=co.pair(),contrast=increment.pair(),sign=sign,
                sep=sep.pair(),cells=cells,test=value_hi,far=guard)


def run():
    rows = [r for f in FILES for r in verified(f)["records"] if r["L"]==12]
    p0 = {.38:box(verified(COLD[0])["cold"]["P0"]),.39:box(verified(COLD[1])["P0"])}
    info = provenance((*MODULES,"descent_check","descent_check_modes","descent_check_anchor"),
                      inputs(TRACES,"strong",8)+COLD+FILES)
    return dict(**info,numpy=np.__version__,threads=1,passed=True,
                records=[calibrate(r,p0[r["delta"]]) for r in rows],
                scope="Directed pressure, ground and coupling inputs. max_offset "
                "only rounds the interval endpoints for subsequent floating use.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
