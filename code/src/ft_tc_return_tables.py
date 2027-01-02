"""Remove the known linear-in-x spin energy, then interpolate determinant jets."""
from ft_tc_return_nodes import (B,W,D,U,NB,ND,ORDER,BASE,CODE,roots,I,S,ONE,ZERO,
    pm,pt,fmt,power,demand,sha,provenance,write,gzip,json,Path,argparse)
from ft_tc_crossing_fredholm import conv, taylor_exp
from ft_tc_bridge_thermal import response
from ft_tc_scale_field import weights
from math import factorial

MODULES = (*CODE,"return_tables","bridge_thermal","upper_bounds","rectangle")
J = 4


def transform(b,d,data):
    a = response(1/b,d).v
    # A_j = sum_n (-n)^j (-1)^n E_n exp(-n beta alpha x) / j!
    lines = [[ONE]+[ZERO]*ORDER]
    for n,col in enumerate(data,1):
        lines.append(conv([I(*v) for v in col], taylor_exp(-n*b*a,ORDER),ORDER))
    rows = [[sum((v*((-1)**n*(-n)**j) for n,v in enumerate(z)),ZERO)/factorial(j)
             for z in zip(*lines)] for j in range(J+1)]
    demand(not any(k.sign() for k in rows[0][:2]),"linear pressure")
    rows[0][:2] = [ZERO,ZERO]
    return [a]+[v for line in rows for v in line]


def dct(data,order):
    """Batch transform with exact integer centres and directed residuals."""
    nodes = roots(order)
    mat = list(zip(*[weights(t)[:order] for t in nodes]))
    for row in zip(*data,strict=True):
        m = [(x.lo+x.hi)//2 for x in row]
        rad = sum(x.hi-z for x,z in zip(row,m))
        norm = sum(abs(v) for v in m)
        curve = []
        for j,values in enumerate(mat):
            div = S*(2*order if not j else order)//2
            val = sum(v.lo*z for v,z in zip(values,m))
            pad = rad*S+norm*max(v.hi-v.lo for v in values)
            curve.append(I((val-pad)//div,-(-(val+pad)//div)))
        yield curve


def run(folder):
    folder = folder.resolve()
    files = [folder/name for name in ("nodes.json","nodes.jsonl.gz")]
    meta = json.loads(files[0].read_bytes())
    demand(meta["passed"] and (meta["NB"],meta["ND"],meta["K"])==(NB,ND,ORDER)
           and meta["payload"]==sha(files[1]),"source")
    info = provenance(MODULES,files)
    table = []
    with gzip.open(files[1],"rt",encoding="ascii") as ins:
        for j,y in enumerate(roots(ND)):
            z = []
            for i,x in enumerate(roots(NB)):
                r,k,data = json.loads(next(ins))
                demand((r,k)==(j,i),"grid")
                z.append(transform(B+W*x,D+U*y,data))
            table.append([v for curve in dct(z,NB) for v in curve])
            print(j,flush=True)
        demand(not ins.read(),"trailing data")
    # Each coefficient is a polynomial in (beta-centre)/width and (d-D)/U.
    polys = list(dct(table,ND))
    out = folder/"curves.jsonl.gz"
    check = out.exists()
    with gzip.open(out,"rt" if check else "xt",encoding="ascii",newline="\n") as stream:
        for k in range(0,len(polys),NB):
            a = [[[v.lo,v.hi] for v in row] for row in polys[k:k+NB]]
            row = json.dumps(a,separators=(",",":"))+"\n"
            if check:
                demand(row==next(stream),"table mismatch")
            else:
                stream.write(row)
        if check:
            demand(not stream.read(),"extra rows")
    demand(info==provenance(MODULES,files),"data drift")
    write(folder/"curves.json",dict(**info,passed=True,price_order=J,payload=sha(out)))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder",type=Path,required=True)
    run(parser.parse_args().folder)
