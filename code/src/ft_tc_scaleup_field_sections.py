"""Fixed longitudinal sections. Existence and globality at isolated quartic roots."""
import argparse
from pathlib import Path
from scipy.optimize import brentq

from ft_tc_scaleup_field_fold import (SOURCES,I,S,alpha,certify,demand,hull_intersect,mid,
                                      provenance,pt,quartic_box,write)
from ft_tc_scaleup_field_rings import FIELDS


def temperature(d):
    def f(y):
        return quartic_box(pt(str(y)),d).v.lo/S
    # Float only proposes a box, not used to decide a sign.
    proposal=brentq(f,.126,.30,xtol=1e-14)
    t=pt(str(proposal))+I(-10**48,10**48)
    steps=[]
    for _ in range(2):
        y=mid(t)
        ft=-quartic_box(t,d,"beta").d/(t*t)
        demand(ft.lo>0,"quartic slope")
        image=y-quartic_box(y,d).v/ft
        demand(t.lo<image.lo<=image.hi<t.hi,"interval Newton")
        steps.append(dict(T=t.pair(),F_T=ft.pair(),image=image.pair()))
        t=image
    return t,steps


def section(label):
    d=pt(label)
    t,steps=temperature(d)
    z=alpha(t,d)
    c=quartic_box(t,d,"beta")
    ft=-c.d/(t*t)
    opts=dict(q="3.2",c="1.5") if d.lo<pt(".04").lo else {}
    proof=certify(t,d,"root",**opts)
    a2=I(*[pt(v).lo for v in proof["local"]["a2"]])
    a=hull_intersect(z.v,-a2)
    demand(ft.lo>0 and z.d.sign()!=0 and c.v.sign()==0,"upper root")
    return dict(delta=label,T=t.pair(),g=(1/(4*a.sqrt())).pair(),F_T=ft.pair(),
                A=z.d.pair(),Q_over_P=(t*z.d/a).pair(),steps=steps,global_at_root=proof)


def run():
    labels=sorted(set(FIELDS[:-1])|{"0.044","0.0448","0.045"},key=float)
    rows=[]
    for d in labels:
        row=section(d)
        print(d,row["T"][0][:15],row["A"][0][:14],flush=True)
        rows.append(row)
    return dict(**provenance((*SOURCES,"scaleup_field_sections","scaleup_field_rings")),
                passed=True,cases=rows,scope="Each stated root is unique in its small bracket. "
                "Does not exclude other roots elsewhere; no interpolation between fields.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run())
