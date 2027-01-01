"""Upper one-sided slope of Q/P on the certified first-order branch."""
import argparse
from pathlib import Path
from scipy.optimize import root

from ft_tc_scaleup_field_fold import (I,S,pt,alpha,quartic_box,sextic_box,certify,
                                      demand,write,provenance,SOURCES)
from ft_tc_upper_join import verified

def box(pair):
    return I(pt(pair[0]).lo,pt(pair[1]).hi)


def derived(t,d,ft,c):
    z=alpha(t,d)
    mm=z.dd+ft*ft/(2*c)
    ratio=(z.d+t*mm)/z.v-t*(z.d/z.v)*(z.d/z.v)
    return dict(Mtt=mm,ratio_T=ratio)


def probe(t,d):
    f=quartic_box(t,d,"beta")
    c=sextic_box(t,d)["a6"]
    return f.v,derived(t,d,-f.d/(t*t),c)


def bracket(key,seed):
    def guess(z):
        f,u=probe(*[pt(str(v)) for v in z])
        return [f.lo/S,u[key].lo/S]
    v=root(guess,seed,tol=1e-12)
    tc,dc=map(lambda x:pt(str(x)),v.x)
    region=dc+I(-10**49,10**49)
    temp=tc+I(-10**49,10**49)
    ft=-quartic_box(temp,region,"beta").d/(temp*temp)
    fd=quartic_box(temp,region,"delta").d
    demand(ft.lo>0 and fd.lo>0,"root slope")
    faces=[]
    for sign in (-1,1):
        d=dc+I(sign*10**49)
        a,b=temp.lo,temp.hi
        value=lambda t:quartic_box(I(t),d,"beta").v.sign()
        demand(value(a)<0<value(b),"root bracket")
        # End points already have fixed signs; contract with the box derivative.
        t=temp
        for _ in range(3):
            y=I((t.lo+t.hi)//2)
            u=y-quartic_box(y,d,"beta").v/ft
            demand(t.lo<u.lo<=u.hi<t.hi,"interval Newton")
            t=u
        f,q=probe(t,d)
        demand(not f.sign() and q[key].sign()==sign,"opposite signs")
        faces.append(dict(T=t.pair(),delta=d.pair(),value=q[key].pair()))
    return dict(T=temp.pair(),delta=region.pair(),F_T=ft.pair(),F_D=fd.pair(),
                faces=faces,global_at_root=certify(temp,region,"root"))


def run(source):
    vals=verified(source)
    rows=[]
    for row in vals["cases"]:
        t,d=box(row["T"]),pt(row["delta"])
        c=box(row["global_at_root"]["local"]["a6"])
        v=derived(t,d,box(row["F_T"]),c)
        demand(all(a.sign() for a in v.values()),"endpoint signs")
        rows.append(dict(delta=row["delta"],**{k:a.pair() for k,a in v.items()}))
    roots=dict(ratio_T=bracket("ratio_T",(.256,.263)),Mtt=bracket("Mtt",(.247,.303)))
    return dict(**provenance((*SOURCES,"scaleup_field_factor","upper_join"),[source]),passed=True,
                cases=rows,brackets=roots,scope="Sign changes on the first-order side of the "
                "tricritical line. At least one zero per indicated bracket, not uniqueness.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result=run((args.output.parent/"sections.json").resolve())
    for k,v in result["brackets"].items():
        print(k,v["T"],v["delta"])
    write(args.output,result)
