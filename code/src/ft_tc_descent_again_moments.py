"""Integer circular traces for a polynomial test of the infinite-chain pressure."""
import argparse
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import gzip
import json
from ft_tc_enclosure import I,S,ONE,scaled
from ft_tc_descent_again_zero import DC,MODULES,demand,provenance,write
from ft_tc_crossing_moments import make
from ft_tc_scale_field import sha

CODE=(*MODULES,"enclosure","crossing_moments","deep_trace","descent_again_moments")
DEPTH=256
ORDER=72
DEN=2*DC.denominator
N=8


def moments(n,depth=DEPTH,order=ORDER):
    """Integer numerator powers in the unshifted Hamiltonian, then round once."""
    demand(1<=n<=8 and 2*order<=depth and DEN%5==0,"trace grid")
    raw,diag=make(n,order,0)
    rows=[(a*(DEN//5)+m*DC.numerator,*ls) for a,m,*ls in raw]
    v=[0]*(len(raw)+1)
    for i,_ in diag:
        v[i]=1
    table=[[] for j in range(order+1)]
    den=1
    for m in range(depth+1):
        if m:
            v=[d*v[i]+(DEN//2)*(v[a]+v[b]+v[c]+v[e]+v[f]+v[g]+v[h]+v[j])
               for i,(d,a,b,c,e,f,g,h,j) in enumerate(rows)]
            v.append(0)
            den*=DEN
        for j in range(min(order,m//2)+1):
            u=S*sum(v[i+j]*mult for i,mult in diag)
            table[j].append((u//den,-(-u//den)))
    demand(table[0][0][0]==(1<<n)*S and table[1][0][0]==S*n*(1<<n)//4,"short trace")
    return table


def budget():
    # |h|=sqrt(L). beta<=8 and beta*sqrt(L)<=8. Unshifted row sum <50.
    demand(N*(8*(F(".2")+DC/2)+4)<50 and
           2*(1<<N)*50**(DEPTH+1)*S<factorial(DEPTH+1) and
           2*50<DEPTH+2,"exponential tail")
    idx=2*(ORDER+1)
    demand(idx<=DEPTH and 2*32**2<(idx+1)*(idx+2),"field tail ratio")


def run(folder):
    folder.mkdir(exist_ok=True,parents=True)
    payload=folder/"powers.jsonl.gz"
    data=provenance(CODE)
    budget()
    with gzip.open(payload,"xt",encoding="ascii",newline="\n") as out:
        for n in range(1,N+1):
            line=moments(n)
            out.write(json.dumps(line,separators=(",",":"))+"\n")
            print(n,flush=True)
    demand(data==provenance(CODE),"source drift")
    write(folder/"moments.json",dict(**data,passed=True,d=str(DC),depth=DEPTH,order=ORDER,
                            n=N,scale=S,payload=sha(payload)))


def load(folder):
    from ft_tc_upper_join import verified
    files=[folder/"moments.json",folder/"powers.jsonl.gz"]
    m=verified(files[0])
    demand(m["passed"] and m["payload"]==sha(files[1]) and
           (m["depth"],m["n"],m["order"],m["d"],m["scale"])==
           (DEPTH,N,ORDER,str(DC),S),"moment identity")
    budget()
    with gzip.open(files[1],"rt",encoding="ascii") as inp:
        rows=[json.loads(row) for row in inp]
    demand(len(rows)==N and all(len(t)==ORDER+1 and all(len(v)==DEPTH+1-2*j
           for j,v in enumerate(t)) for t in rows),"moment shape")
    return rows,files


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    run(p.parse_args().output)
