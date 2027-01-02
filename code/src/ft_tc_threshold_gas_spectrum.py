"""Integer spectral-count witnesses for the ferromagnetic spin ring."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from scipy.linalg import cholesky, eigh

from ft_tc_global_report import ROOT, write
from ft_tc_scale_field import provenance
from ft_tc_open_trace import demand


RUN = ROOT/"results/runs/2027-01-02-ft-tc-threshold/gas"
CODE = ("global_report","scale_field","open_trace","threshold_gas_spectrum")
SCALE = 5_000_000
REF_D = F(".148")
REF_H = F(".6542")
SIZES = (10,12)


def source(names=CODE,files=()):
    return dict(**provenance(names,files),threads=1,numpy=np.__version__,scipy=scipy.__version__)


class Orbit:
    """O has disjoint signed indicator columns. The metric is O.T O = diag(m)."""
    def __init__(self,n,characters=None):
        demand(n in (6,8,10,12),"ring size")
        self.n = n
        size = 1<<n

        def rot(i,k):
            return ((i<<k)%size)+(i>>(n-k))

        def images(i):
            flip = int(format(i,f"0{n}b")[::-1],2)
            if characters is None:
                return [(rot(j,k),1) for j in (i,flip) for k in range(n)]
            a,b = characters
            return [(i,1),(flip,a),(rot(i,n//2),b),(rot(flip,n//2),a*b)]

        seen = set()
        label = {}
        reps,m = [],[]
        for i in range(size):
            if i in seen:
                continue
            vals = images(i)
            signs = dict(vals)
            seen.update(signs)
            if any(signs[j]!=v for j,v in vals):
                continue
            for j,v in signs.items():
                label[j] = len(reps),v
            m.append(len(signs))
            reps.append(i)
        demand(len(seen)==size and sum(m)==len(label),"orbit coverage")
        self.label,self.reps,self.m = label,reps,m
        self.walls = [(i^rot(i,1)).bit_count() for i in reps]
        self.up = [i.bit_count() for i in reps]
        a = np.zeros((len(m),len(m)),dtype=np.int64)
        for i,r in enumerate(reps):
            for j in range(n):
                k,t = label.get(r^(1<<j),(0,0))
                a[i,k] += t
        self.links = [[(int(j),int(a[i,j])) for j in np.nonzero(a[i])[0]]
                      for i in range(len(m))]
        self.a = a
        self.root = np.sqrt(m)
        g = a*np.array(m)[:,None]
        demand(np.array_equal(g,g.T),"orbit symmetry")
        self.v = .5*a*self.root[:,None]/self.root[None,:]
        if characters is None:
            demand(sum(m)==size and np.all(a.sum(axis=1)==n),"invariant basis")

    def ham(self,d,h):
        return np.diag(.4*np.array(self.walls)+float(d)*np.array(self.up))-float(h)*self.v

    def integer(self,d,h,t):
        # Exact entries, with bounds far below int64 for the supported inputs.
        factors = [F(2,5)*SCALE,d*SCALE,t*SCALE,h*SCALE/2]
        demand(all(abs(q)<40*SCALE and q.denominator==1 for q in factors),"matrix grid")
        wall,site,level,step = map(int,factors)
        a = np.diag([wall*w+site*z-level for w,z in zip(self.walls,self.up)])-step*self.a
        return a*np.asarray(self.m,dtype=np.int64)[:,None]


@lru_cache(maxsize=3)
def symmetric(n):
    return Orbit(n)


def shifted(block,d,h,t,trial,mu):
    """Certify lambda_rank > t via an exact low-rank lift and a Gram residual."""
    a = block.integer(d,h,t)
    m = len(block.m)
    if trial is None:
        trial = np.empty((m,0))
    demand(trial.shape[0]==m and trial.shape[1]<=2,"lift rank")
    w = np.rint(SCALE*trial*block.root[:,None]*np.sqrt(2.)).astype(np.int64)
    # Each exact dot product below is safe, independently of the summation order.
    cap = 2**62
    def safe(z):
        return int(np.max(np.abs(z),initial=0))**2*z.shape[1]<cap
    demand(safe(w) and int(abs(a).max())*SCALE<cap,"integer matrix products")
    mtx = a*SCALE + w@w.T
    demand(int(abs(mtx).max())<cap,"lifted matrix")
    chol = cholesky(mtx/float(SCALE**2)-float(mu)*np.eye(m),lower=True)
    b = np.rint(SCALE*chol).astype(np.int64)
    demand(safe(b),"Gram safety")
    rem = mtx-b@b.T
    demand(abs(rem).max()<cap//m,"residual safety")
    margin = int(np.max(np.sum(abs(rem),axis=1)))
    # Gershgorin is applied to mtx - B B^T directly, preserving its diagonal shift.
    diag = np.diag(rem)
    floor = int(np.min(diag+abs(diag)-np.sum(abs(rem),axis=1)))
    demand(floor>0,"rank certificate")
    return dict(dimension=m,rank=w.shape[1],margin=floor,residual=margin)


def uniform(n):
    """Control the first gap in the invariant sector. Ferromagnetism transfers it."""
    block = symmetric(n)
    steps = []
    spacing = 32
    # Round an upper trial energy to 1e-4, then certify by an integer Rayleigh test.
    for j in range(2*spacing+1):
        h = F(j,spacing)
        levels,vec = eigh(block.ham(REF_D,h),subset_by_index=[0,0])
        upper = F(int(np.ceil(levels[0]*10000))+1,10000)
        x = [int(v) for v in np.rint(10**10*vec[:,0]/block.root)]
        mtx = block.integer(REF_D,h,upper)
        test = sum(x[i]*x[j]*int(mtx[i,j]) for i,j in zip(*np.nonzero(mtx)))
        demand(test<0,"Rayleigh upper")
        threshold = upper+F(".48")
        z = shifted(block,REF_D,h,threshold,vec,F(".01"))
        steps.append(dict(j=j,upper=str(upper),rayleigh=test,**z))
    gap = F(".48")-n*(F(1,2*spacing)+F(".002"))
    demand(gap>F(".25"),"first gap extension")
    return dict(n=n,steps=steps,spacing=spacing,gap=str(gap))


def count_two(n):
    """All states, including nonsymmetric excitations, via four commuting characters."""
    s = symmetric(n)
    e,v = eigh(s.ham(REF_D,REF_H),subset_by_index=[0,1])
    threshold = F(int(np.floor((e[1]+.052)*10000)),10000)
    groups = []
    for a,b in ((1,1),(1,-1),(-1,1),(-1,-1)):
        block = Orbit(n,(a,b))
        trial = None
        if a==b==1:
            trial = (v/s.root[:,None])[[s.label[k][0] for k in block.reps]]
        info = shifted(block,REF_D,REF_H,threshold,trial,F(".002"))
        groups.append(dict(reversal=a,half_turn=b,**info))
    demand(sum(x["dimension"] for x in groups)==1<<n and
           sum(x["rank"] for x in groups)==2,"complete sector partition")
    return dict(n=n,energy=str(threshold),groups=groups)


def run():
    info = source()
    rows = []
    for n in SIZES:
        refs = count_two(n)
        print(n,"second rank",refs,flush=True)
        table = uniform(n)
        rows.append(dict(reference=refs,uniform=table))
    demand(info==source(),"source drift")
    return dict(**info,passed=True,scale=SCALE,delta=str(REF_D),h=str(REF_H),rings=rows,
                scope="Finite spin rings. Rank upper bounds refer to eigenvalue counts below a threshold.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    write(parser.parse_args().output,run())
