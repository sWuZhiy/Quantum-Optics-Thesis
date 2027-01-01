"""Fixed-coupling brackets on both sides of the change in reentry."""
from ft_tc_scaleup_field_fold import (pt,I,S,alpha,certify,demand,fmt,mid,quartic_box,
                                      write,provenance,SOURCES)
from ft_tc_global import ingredients,exponential
from ft_tc_enclosure import scaled
from pathlib import Path
import argparse


def pencils(t,d,g):
    z=ingredients(t,d,40)
    coeff=1/(16*g*g)
    x=z["x"]
    q=pt("2.65")
    theta=x*pt("1.75")
    L=exponential(coeff/t,40)
    r=L-theta
    w=L*(2*q)-x*(q*q)-z["xv"]
    def entry(i,j):
        a,b,e,f=[mat[i][j] for mat in z["m"]]
        c=r*r*((L if i==j else 0)-a)-(L-2*theta)*b-e
        tail=f-2*theta*e+theta*theta*b
        return w*c-tail*(2*q),L*c-tail
    (aa,u),(ab,v),(bb,l)=entry(0,0),entry(0,1),entry(1,1)
    lower=(aa*bb-ab*ab).exact_zeros(1)
    upper=(u*l-v*v).exact_zeros(1)
    lead=z["gap"]*(coeff-z["a"])/t
    demand(not (lower.t[1]-lead*4*q*q).sign() and
           not (upper.t[1]-lead).sign(),"determinants at zero")
    return w,r,aa+bb,lower,upper

from ft_tc_rectangle_nodes import roots

N=16
T0,T1=pt(".2067"),pt(".2097")
D,G=pt(".04"),pt(".425193")
MID=(T0.inv()+T1.inv())/2
HALF=(T0.inv()-T1.inv())/2
CODE=(*SOURCES,"scaleup_field_witness_nodes","rectangle_nodes")


def node(j):
    t=1/(MID+HALF*roots(N)[j])
    result=pencils(t,D,G)
    table=[]
    for idx,v in enumerate(result):
        vec=v.t[1:] if idx>=3 else v.t
        table.extend([[z.lo,z.hi] for z in vec])
    return dict(T=t.pair(),values=table)


def run():
    rows=[]
    for j in range(N):
        rows.append(node(j))
        print("thermal node",j,flush=True)
    return dict(**provenance(CODE),passed=True,delta=D.pair(),g=G.pair(),T=[T0.pair()[0],
                T1.pair()[1]],N=N,rows=rows)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run())
