"""Second quadrature on all a intervals, integer endpoints only.

Reads only the proposed intervals. All source weights, all sums, the sign
checks and the cover are recomputed with integer arithmetic. No calls to
BLAS, transcendental library functions or a polynomial root finder.
"""
import argparse
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import platform


BASE="a45f41dfe9b1105a43522dcf8dd4f56da04bcb69"
BITS=112
P=1<<BITS
ORDER=22
M=64
JOBS=6


def check(ok):
    if not ok: raise ArithmeticError("family proof failed")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def get(s):
    h,_,q=s.partition(".")
    check(h.isdigit() and (not q or q.isdigit()))
    n=int(h+q)*P
    d=10**len(q)
    return n//d,(n+d-1)//d


def mul(a,b):
    return a*b>>BITS


def up(a,b):
    return (a*b+P-1)>>BITS


def expneg(x):
    """Bracket exp(-x/P) in units of 1/P."""
    if x>=96*P:
        return 0,1
    u=x>>32
    hi=P-u+up(u,u+1)//2+1
    z=u+1
    lo=P-z+mul(z,z)//2-up(up(z,z),z)//6-1
    for _ in range(32):
        lo=mul(lo,lo)
        hi=up(hi,hi)
    return lo,hi


def poly(q):
    """Exactly scale P_k(q/P) by k! P^k."""
    z,b,f=1,q,1
    for k in range(2,ORDER+1):
        z,b=b,(2*k-1)*q*b-(k-1)**2*P*P*z
        f*=k*P
    return z,b,f


@lru_cache(None)
def nodes():
    # Bracket P_22 zeros by sign. Weights use P'_22(z) = 22 P_21(z)/(1-z^2).
    roots=[]
    a=-P
    for j in range(1,257):
        b=2*P*j//256-P
        left=poly(a)[1]
        check(left and poly(b)[1])
        if left*poly(b)[1]<0:
            l,h=a,b
            while h-l>1:
                c=(l+h)//2
                test=poly(c)[1]
                check(test!=0)
                if test*left>0:l=c
                else:h=c
            q,_,scale=poly(l)
            # |P'_21| <= 21^2 on [-1,1] by Markov.
            v=abs(q)*ORDER*P//scale
            low,high=v-442,v+443
            check(low>0)
            w0=2*P*(P*P-max(h*h,l*l))//(ORDER*ORDER*high*high)
            w1=2*P*(P*P-min(h*h,l*l))//(ORDER*ORDER*low*low)+1
            check(w1-w0<10**10 and w0>0)
            roots.append((l,h,w0,w1))
        a=b
    check(len(roots)==ORDER and sum(r[2] for r in roots)<=2*P<=sum(r[3] for r in roots))
    out=[]
    for j in range(M):
        for l,h,w0,w1 in roots:
            lo=(2*P*j+P+l)//(2*M)
            hi=(2*P*j+P+h)//(2*M)+1
            out.append((lo,hi,w0//(2*M),w1//(2*M)+1))
    return out


def geometry(a,b):
    c=min(10*P,P*P//(2*b)) if b else 10*P
    d=min(10*P,P*P//(2*a)+1) if a else 10*P
    u,v=min(P//2,10*a),min(P//2,10*b)
    for l,h,wl,wh in nodes():
        j,k=mul(c,l),up(d,h)
        x,y=mul(u,l),up(v,h)
        w,z=mul(c,wl),up(d,wh)
        yield (x,y,mul(j,P-up(y,y)),up(k,P-mul(x,x)),w,z)
        yield (P-y,P-x,mul(j,mul(P-y,2*P-y)),up(k,up(P-x,2*P-x)),w,z)
        x,y=10*mul(a,l),10*up(b,h)
        yield (P+x,P+y,10*mul(l,mul(P+x,2*P+x)),10*up(h,up(P+y,2*P+y)),10*wl,10*wh)


def integral(a,b,l,h):
    # Stores lower and upper for J_0..3 and W_0..2 at each end of the p box.
    left_l,left_h,right_l,right_h=([0]*7 for _ in range(4))
    for low,high,u,v,w,z in geometry(a,b):
        x,y=mul(low,low),up(high,high)
        t,r=mul(u,u),up(v,v)
        # Lower at p_low uses its upper endpoint, upper at p_high the lower one.
        for p0,p1,s1,s2 in ((l[0],l[1],left_l,left_h),(h[0],h[1],right_l,right_h)):
            j=mul(w,expneg(r+up(y,p1))[0])
            k=up(z,expneg(t+mul(x,p0))[1])
            for i in range(3):
                s1[i]+=j
                s2[i]+=k
                s1[i+4]+=mul(j,t)
                s2[i+4]+=up(k,r)
                j,k=mul(j,x),up(k,y)
            s1[3]+=j
            s2[3]+=k
    # Uniform integral error 1e-9, GL remainder plus real tails.
    pad=P//10**9+1
    for vals,s in ((left_l,-1),(left_h,1),(right_l,-1),(right_h,1)):
        for i in range(7):vals[i]+=s*pad
        check(min(vals)>0)
    return left_l,left_h,right_l,right_h


def prove(row):
    x,y=row["a"]
    a,b=get(x),get(y)
    l,h=map(get,row["p"])
    check(0<l[0]<l[1]+1<=h[0] and h[1]<4*P and 0<=a[0]<b[1]<=3*P//4)
    lo,u,v,hi=integral(a[0],b[1],l,h)
    r=3*lo[1]**2-u[0]*u[2]
    s=v[0]*v[2]-3*hi[1]**2
    t=3*P*(6*v[1]*v[5]-u[4]*u[2]-u[0]*u[6])+5*l[0]*v[1]*v[2]-h[1]*u[0]*u[3]
    # Recompute p times the difference as one interval to avoid excess slack.
    z=5*v[1]*v[2]-u[0]*u[3]
    t=max(t,3*P*(6*v[1]*v[5]-u[4]*u[2]-u[0]*u[6])+min(l[0]*z,h[1]*z))
    signs=[k*10**16//(P*P) for k in (r,s,t//(3*P))]
    check(min(signs)>0)
    return signs
def run(source,j,out):
    rows=json.loads(source.read_bytes())["cells"]
    check(0<=j<JOBS and rows[0]["a"][0]=="0" and rows[-1]["a"][1]=="0.75"
          and 9*get(rows[-1]["p"][0])[0]>16*P)
    check(all(r["a"][1]==s["a"][0] for r,s in zip(rows,rows[1:])))
    out=out/str(j)
    out.mkdir(exist_ok=False,parents=True)
    (out/"status.txt").write_text("start",encoding="ascii")
    values=[]
    for i in range(j,len(rows),JOBS):
        v=prove(rows[i])
        values.append([i,*v])
        if len(values)%5==0:
            (out/"status.txt").write_text(str(i)+"/"+str(len(rows)),encoding="ascii")
    record=dict(base=BASE,J="-0.2",omega="1",seed=None,python=platform.python_version(),
         hashes={"code/src/ft_tc_crossing_family_integer.py":sha(Path(__file__)),
             "results/runs/2027-01-02-ft-tc-crossing/readout/family.json":sha(source)},
         job=j,total=len(rows),passed=True,bits=BITS,panels=M,order=ORDER,
         margins_in_1e_16=values)
    with (out/"proof.json").open("x",encoding="ascii",newline="\n") as f:
        json.dump(record,f,separators=(",",":"))
        f.write("\n")
    (out/"status.txt").write_text("complete",encoding="ascii")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",required=True,type=Path)
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("--id",type=int,required=True)
    job=p.parse_args()
    run(job.input,job.id,job.output)
