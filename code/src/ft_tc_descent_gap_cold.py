"""Finite-ring cold-side sign criterion on the entire temperature interval (0,0.04]."""
import argparse
import os
if __name__ == "__main__":
    for key in ("MKL_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"
import numpy as np
import scipy
from pathlib import Path
from ft_tc_descent_gap_local import NAMES,Doublet,require,control,provenance,write
from ft_tc_scaleup_field_activation import excitations
from ft_tc_scaleup_field_rings import levels
from ft_tc_descent_gap_local import stiffness


def inspect(z,d,t=.04):
    n=z.n
    p=z.at_field(d)
    p["kappa"]=stiffness(z,p)
    e,u,w=excitations(n,p['h'],d)
    q,m=levels(n,d,0)
    q=q-q.min()
    j=np.argmin(e)
    g=e[j]
    require(abs(g-p["gap"])<1e-10 and abs(u[j]-p["gap_x"])<1e-9,"lowest state")
    require(w[j]==1 and np.partition(e,1)[1]-g>1e-5 and q[q>0].min()>g,"multiplicity")
    tail=m[q>0]@np.exp(-(q[q>0]-g)/t)
    weights=w*np.exp(-(e-g)/t)
    a=t*weights.sum()/n
    b=weights@abs(u)/n
    y=control(n,p,t,-a,b,weights.sum())
    require(y["derivative_error"]<.5 and y["gap_bound"]>t and tail<1,"uniform control")
    require(abs(min(u)-u[j])<1e-9 and abs(u[j])>1e-7,"sign and spectral ordering")
    return dict(n=n,d=d,zero=p,normal_tail=tail,minimum=min(u),negative=int(w[u<0].sum()),
                scaled_width=y["width_over_Y"],gap_lower=y["gap_bound"],
                derivative=y["derivative_error"],initial_only=bool(min(u)<0))


def run():
    names=(*NAMES,"descent_gap_cold")
    info=provenance(names)
    rows=[]
    for n in (10,12,14):
        z=Doublet(n)
        for d in (.125,.145,.1476,.14768,.14769,.1477,.148):
            row=inspect(z,d)
            rows.append(row)
            print(n,d,row["minimum"],row["derivative"],flush=True)
    require(info==provenance(names),"source drift")
    return dict(**info,passed=True,rows=rows,T_max=.04,threads=1,numpy=np.__version__,
                scipy=scipy.__version__,scope="Local uniform derivative and spectral sign "
                "at numerical inputs. Negative gap slope implies only an initial rise.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
