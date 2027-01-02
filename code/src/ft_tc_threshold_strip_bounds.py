"""Certified tails at larger transverse fields using actual low minors."""
from ft_tc_threshold_strip_grid import (B,W,D,U,NB,ND,ORDER,BASE,ROOT,SOURCES,inputs,
    I,S,ONE,ZERO,pt,power,demand,sha,provenance,write,gzip,json,Path,argparse,J,ring,
    SOURCE,zero,elementary,F,exp,fmt,lru_cache,pm)
from ft_tc_descent_bounds import (TAGS,tail,enclose,product,deriv,poisson,geometric,comb,factorial)

CODE = (*SOURCES,"return_bounds","descent_bounds","threshold_strip_bounds")
X = pt(".10")
V = pt(".0015")
LOW = pt(".19")
CAP = 10**11


def budget():
    notes = []
    for axis,c,h,r in (("beta",B,W,2),("d",D,U,56)):
        half = h*(r*r+1)/(2*r)
        im = h*(r*r-1)/(2*r)
        b,k,d = (c-half,c+half,D-U) if axis=="beta" else (B-W,B+W,c-half)
        q = exp(-b*d)
        a = pt(".8")+d
        w = exp(-b*a/2)
        demand((pt(".03")*(1-q-pt(".03"))-w*w).lo>0,"simple zero-field root")
        z = w/(pt(".97")-q)
        j = (1+exp(-b*a))/a
        alpha = (j+4*z*w/d+2*z*z*q*q/pt(".23"))/(4*pt(".97")*pt(".97")*(1-z*z))
        demand(d.lo>pt(".23").hi and alpha.hi<pt(".65").lo,"thermal response")
        phase = im*(pt(".4") if axis=="beta" else k/2)
        bound = (1+q)*exp(phase+k*X*(alpha+1/(4*d)))/pt(".97")
        total = sum(power(bound,i)*(i**J+1)/factorial(i) for i in range(9))
        demand(total.hi<CAP*S, "analytic coefficient majorant")
        notes.append(dict(axis=axis,alpha=fmt(alpha.hi),major=fmt(total.hi)))
    return notes


@lru_cache(None)
def interpolation(j):
    err = tail(NB,F(2),CAP,j)+2*NB*NB**(2*j)*tail(ND,F(56),CAP)
    return enclose(err/F("3.75")**j)



def strength(b):
    d = pt(".38")
    lam,rho = zero(b,d)
    p = [ring(n,b,F(".38"),lam,rho) for n in range(1,9)]
    return [[v.hi for v in row[0]] for row in elementary(p,rho,0,ORDER)[1:]]


def create(path):
    info = provenance(CODE,inputs(SOURCE,"strong",8))
    notes = budget()
    rows = {str(k):strength(ONE*k/8) for k in range(37,99)}
    demand(info==provenance(CODE,inputs(SOURCE,"strong",8)),"sources changed")
    write(path,dict(**info,passed=True,threads=1,rows=rows,ellipses=notes))


@lru_cache(512)
def coefficients(k,table):
    """Bounds on omitted coefficients starting at x^(ORDER+1).

    For j<=ORDER use the computed elementary minor; the first omitted
    minor coefficient uses the single-site exponential majorant.
    """
    b = ONE*k/8
    z = b*pt(".24")
    g = b/(4*pt(".38"))
    tr = 1+exp(-b*pt(".38"))
    result = []
    for n,line in enumerate(table,1):
        known = sum(I(u)*power(n*z,ORDER+1-i)/factorial(ORDER+1-i)
                    for i,u in enumerate(line))
        unknown = power(tr,n)/factorial(n)*power(n*g,ORDER+1)/factorial(ORDER+1)
        result.append((known,unknown))
    return result


def error(rows,k,x):
    # beta in [(k-2)/8,(k-1)/8]. Use positivity before normalization.
    b = ONE*k/8
    demand(37<=k<=98 and 0<x.lo==x.hi<=X.hi,"bound domain")
    nrm = exp(pt(".4")/4+pt(".005")*b)
    g = b/(4*pt(".38"))
    tr = 1+exp(-b*pt(".38"))
    table = tuple(tuple(v) for v in rows[str(k)])
    co = coefficients(k,table)
    support = [I(v) for v in table[-1]]
    # E8/x and U=p1-p1(0), with their first two x derivatives.
    field = [deriv(support[1:],x,i)+power(tr,8)/factorial(8)*
             poisson(8*g,ORDER,x,i)*8*g/(ORDER+1) for i in range(3)]
    dyn = [tr*(exp(g*x)-1),tr*g*exp(g*x),tr*g*g*exp(g*x)]
    h = nrm*pt("1.525")/8
    high = product(product(field,dyn),geometric([a*h for a in dyn]))
    high = [v*power(nrm,9)/7 for v in high]
    z = b*pt(".24")
    money = z+V
    out = {}
    for i,j,l in TAGS:
        # Differentiation before normalization costs 8 + 0.4*n.
        a = [power(x,j),j*power(x,max(0,j-1)),j*(j-1)*power(x,max(0,j-2))]
        low = product(a,high)
        if l:
            low = product(low,[8+9*(pt(".4")+x),9*ONE,ZERO])
        far = 9**j*sum(comb(i,p)*low[p]*power(9*money,i-p) for p in range(i+1))
        # In the positive majorant of the high ranks the least degree
        # after up to two x derivatives is 4. Thus the residual decay is
        # evaluated at the right endpoint of the entire x interval.
        minimum = 9*(k-2)*LOW/8
        demand((minimum*x).hi<4*S,"monotone envelope")
        far *= exp(-minimum*x)
        near = cut = ZERO
        for n in range(1,9):
            amp = power(tr*nrm,n)/factorial(n)
            # Omitted powers in v; replace (J+1-j+m)! by (J+1-j)! m!.
            a = amp*n**j*power(n*V,J+1-j)
            w = n*(g+z+V)
            q = product([power(x,J),J*power(x,J-1),J*(J-1)*power(x,J-2)],
                        [ONE,w,w*w])
            if l:
                q = product(q,[8+n*(pt(".4")+x),n*ONE,ZERO])
            near += a*exp(w*x)*q[i]/factorial(J+1-j)

            # x tail after the exact Taylor shift, not the entire
            # product of the two single-exponential majorants.
            known,unknown = co[n-1]
            r = n*g*x/(ORDER+1-i)
            demand(r.hi<S,"field tail")
            # The (n*z*x)^p/p! factors for the retained minors are positive.
            # Factoring multiple x^(23) leaves exp(n*z*x); a beta derivative
            # can hit 23 of the extracted powers, or this remaining exponential.
            cost = 8+pt(".4")*n+2*(ORDER+1)/z
            coefficient = known+unknown/(1-r)
            shape = [ONE,n*z,n*n*z*z]
            if l:
                shape = product(shape,[cost+n*x,n*ONE,ZERO])
            for m in range(j,J+1):
                order = ORDER+m
                a = [power(x,order),order*power(x,order-1),order*(order-1)*power(x,order-2)]
                factor = power(nrm,n)*n**m*power(V,m-j)/factorial(m-j)
                cut += factor*coefficient*exp(n*z*x)*product(a,shape)[i]
        out[(i,j,l)] = I((far+near+cut).hi)
    return out


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    create(parser.parse_args().output)
