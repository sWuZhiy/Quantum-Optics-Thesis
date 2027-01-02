"""Independent later-temperature spin profiles for the smaller device design."""
import argparse
import os
from pathlib import Path
if __name__=="__main__":
    for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"
import numpy as np
import scipy
from ft_tc_descent_bias_profiles import (Spectrum,package,provenance,write,CODE,LABELS,XMAX)


def run():
    rows = []
    for settings in ((8,6,16,64),(10,8,18,96),(12,8,22,128)):
        length,aux,nodes,stop = settings
        s = Spectrum(length,.38,XMAX,nodes)
        for t in (.16,.165):
            z = package(s,t,aux,stop)
            rows.append(z)
            print(length,t,z["P"]-z["P0"],flush=True)
    return dict(**provenance((*CODE,"descent_bias_late")),passed=True,threads=1,
                records=rows,numpy=np.__version__,scipy=scipy.__version__,
                end=XMAX,columns=LABELS,scope="Two other temperatures at Delta=.38.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    write(p.parse_args().output,run())
