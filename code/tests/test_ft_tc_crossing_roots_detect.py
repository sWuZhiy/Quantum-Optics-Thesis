"""Independent finite and analytic checks for the optical and thermal bounds."""
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import comb, erf, exp, pi, sqrt
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_crossing_roots_detect_static import (
    D,G,X,K0,S,pt,load,HERE,OUT,MOMENTS,Fredholm,Static,verified,box)
from ft_tc_crossing_roots_detect_count import best,RES
from ft_tc_crossing_roots_detect_band import Band,GOALS,NOISY,CLEAN,ROBUST,certify
from ft_tc_crossing_roots_detect_reverse import Distribution
from ft_tc_crossing_roots_detect_cubic import gaussians
from ft_tc_crossing_roots_detect_audit import run
from ft_tc_crossing_roots_detect_modes import gain,factor,classical
from ft_tc_crossing_roots_response import pair_floor
from ft_tc_crossing_roots_gauge import gauge,jw
from ft_tc_crossing_levels import value
from ft_tc_crossing_roots_detect_fourier import CENTER,T0,A,B,blocks
from ft_tc_crossing_roots_detect_mixture import erf as normal,weighted_gaussian


def val(x):
    return (x.lo+x.hi)/(2*S)


def simple_chain(n,j,d,h):
    """Rotated Z basis, exact dense matrices only for tiny rings."""
    sites=np.arange(1<<n)
    spins=1.-2*((sites[:,None]>>np.arange(n))&1)
    diag=(-d*spins-j*spins*np.roll(spins,1,axis=1)).sum(axis=1)
    flip=np.zeros((len(sites),len(sites)))
    for k in range(n):
        flip[sites,sites^(1<<k)]+=.5
    return np.diag(diag)-h*flip,flip,spins


def direct_segments(left,right,length):
    s=np.asarray([(left,*seq,right) for seq in product((-1,1),repeat=length)])
    e=-.2*(s[:,:-1]*s[:,1:]).sum(axis=1)-.02*s[:,1:-1].sum(axis=1)
    w=np.exp(-val(CENTER)*e)
    w/=w.sum()
    return e,w


def oscillator_check(b,omega,n=5):
    H,X,_=simple_chain(n,.2,.02,0.)
    size=1<<n
    g=val(G)
    def ring(cutoff):
        Y=np.diag(np.sqrt(np.arange(1,cutoff)),1)
        M=np.kron(np.diag(np.arange(cutoff))*omega,np.eye(size))
        M+=np.kron(np.eye(cutoff),H)
        M-=2*g/np.sqrt(n)*np.kron(Y+Y.T,X)
        parity=np.array([int(i).bit_count()%2 for i in range(size)])
        sectors=(np.arange(cutoff)[:,None]+parity[None,:]).ravel()%2
        spectra=[np.linalg.eigvalsh(M[np.ix_(sectors==s,sectors==s)]) for s in (0,1)]
        energies=np.concatenate(spectra)
        return np.exp(-b*energies).sum()
    def stat(k):
        x,w=np.polynomial.hermite.hermgauss(k)
        a=4*g/np.sqrt(n*b*omega)
        return sum(t*np.exp(-b*np.linalg.eigvalsh(H-a*h*X)).sum()
                   for h,t in zip(x,w))/(sqrt(pi)*(1-exp(-b*omega)))
    return [ring(k) for k in (9,14,20)],[stat(k) for k in (32,48,64)]

class OpticalChecks(unittest.TestCase):
    def test_small_odd_quantum_ring_vs_static_gaussian(self):
        # Diagnostic convergence with finite photon cutoffs. The proof and
        # all production bounds use the complete, untruncated oscillator.
        for w in (".9","1","1.1"):
            z,y=oscillator_check(4.8,float(w))
            modes=gauge(pt("4.8"),G,5,D,pt(w),pt(".6"))
            self.assertTrue(z[0]<z[1]<z[2])
            self.assertLess(abs(z[1]/z[2]-1),1e-8)
            self.assertLess(max(y)/min(y)-1,1e-12)
            self.assertGreater(z[-1]/y[-1],1)
            self.assertLess(z[-1]/y[-1],(modes["factor"]+modes["free"]*modes["bad"]).hi/S)

    def test_spin_norm_on_both_parities(self):
        # Each bond of XX-YY flips a parallel pair with amplitude two.
        for n in (3,4,5,6):
            q=np.zeros((1<<n,1<<n))
            for j in range(n):
                i=(j+1)%n
                for k in range(1<<n):
                    if ((k>>j)^(k>>i))&1==0:
                        q[k,k^(1<<j)^(1<<i)]+=2
            self.assertLessEqual(max(abs(np.linalg.eigvalsh(q))),n*val(jw(n))+1e-12)
            self.assertLessEqual(val(jw(n)),sqrt(2)+1e-14)

    def test_actual_thermal_chain_bounds_and_mode_gain(self):
        beta=pt("4.8")
        h=pt(".16")
        b=val(beta)
        # Cross-check the nonzero Matsubara sum by the full spin spectrum.
        for n in (5,6):
            H,O,z=simple_chain(n,.2,.02,.16)
            en,Q=np.linalg.eigh(H)
            weights=np.exp(-b*en)
            weights/=weights.sum()
            sample=(Q*Q)@weights
            limits=pair_floor(beta,h,D)
            self.assertGreater(sample@z[:,0],val(limits["z"]))
            self.assertGreater(sample@(z[:,0]*z[:,1]),val(limits["zz"]))
            i,j=np.triu_indices(len(weights),1)
            amp=2*(weights[i]-weights[j])*(Q.T@O@Q)[i,j]**2/n
            w=en[j]-en[i]
            self.assertGreater(amp@w,val(limits["first"]))
            for use in (False,True):
                f=gain(beta,G,n,D,h,conditioned=use)
                exact=0.
                for m in range(1,33):
                    p=(2*m*pi/b)**2
                    c=1/(1+p)
                    if use:
                        c*=1-c/(b*val(f["base"]))
                    exact+=c*(amp@(w/(w*w+p)))
                self.assertGreater(exp(8*val(G)**2*exact),val(f["factor"]))

    def test_classical_endpoint_upper(self):
        for n in (5,7,8):
            H,_,z=simple_chain(n,.7,.08,0.)
            p=np.exp(-np.diag(H))
            p/=p.sum()
            a,b=classical(pt(".7"),pt(".08"),n)
            self.assertLessEqual(p@z[:,0],val(a)+1e-13)
            self.assertLessEqual(p@(z[:,0]*z[:,1]),val(b)+1e-13)

    def test_mode_products_and_half_period(self):
        beta=pt("4.8")
        b=val(beta)
        for v in (gauge(beta,G,1000000,D),factor(beta,G,1000000,D,pt(".16"))):
            k=val(v["lambda2"])
            j=np.arange(1,20001)
            p=(2*pi*j/b)**2
            q=p*(p+1+k)/(p+k)
            self.assertAlmostEqual(np.prod((p+1)/q),val(v["factor"]),places=10)
            a=k/(p+k)
            # Positive Fourier sum. At the half-period the omitted tail is O(1/M).
            approx=(2/b)*np.sum((1+a*a-2*a*(-1.)**j)/q)
            self.assertTrue(0<val(v["variance"])-approx<2e-5)
            self.assertTrue(1<val(v["factor"])<val(v["free"]))

    def test_closed_trace_vs_open_transfer_pressure(self):
        model=load(HERE/"nodes.json.gz")
        for t in (".2067",".2097"):
            f=Static(model,pt(t))
            z=Fredholm(MOMENTS,".04",t,jets=0)
            for h in (".01",".05",".10",".1244",".134",".16"):
                x=pt(h)*pt(h)
                p=f.pressure(x/X)/f.b
                q=value(z,K0,x)
                self.assertLessEqual(max(p.lo,q.lo),min(p.hi,q.hi))

    def test_band_gate_nested_events_and_open_end(self):
        # Direct one-sided bounds and the new aperture code should agree.
        # Separately compare lattice powers to decimal exponentiation.
        model=load(HERE/"nodes.json.gz")
        n=1_000_000
        b=Band(model,pt(".2067"))
        p=b.window(n,n,1170,None)
        q=Distribution.probability(b,n,n,pt(".117"))
        self.assertLessEqual(max(p.lo,q.lo),min(p.hi,q.hi))
        for hi in (False,True):
            trial=b.row(n,hi)[0]
            with localcontext() as ctx:
                ctx.prec=82
                for j in range(0,len(trial),47):
                    v=b.grid.values[j]
                    price=v.lo if hi else v.hi
                    target=(-n*Decimal(price)/S).exp()*S
                    if hi:
                        self.assertGreaterEqual(Decimal(trial[j]),target)
                    else:
                        self.assertLessEqual(Decimal(trial[j]),target)
        a=b.window(n,n,700,1340)
        y=b.window(n,n,720,1320)
        z=b.window(n,n,680,1360)
        self.assertLess(y.lo,a.lo)
        self.assertLess(a.hi,z.hi)
        s=b.window(n,n+3125,700,1340)
        self.assertLessEqual(s.lo,a.lo)
        self.assertGreaterEqual(s.hi,a.hi)

    def test_registered_threshold_counts(self):
        src=verified(OUT/"band.json")
        for key,goals,counts,e in [("clean",GOALS,CLEAN,0),("noisy",NOISY,ROBUST,20)]:
            for g,m,row in zip(goals,counts,src[key]["table"],strict=True):
                p=certify(g,m,e)
                self.assertEqual(p["counts"],row["counts"])
                self.assertEqual(p["failure"].pair(),row["failure"])

    def test_binomial_threshold_with_exact_integer_mass(self):
        k=8
        p,q=pt(".75"),pt(".25")
        bound,idx=best(k,[p],[q])
        def tail(a,j):
            return sum(Fraction(comb(k,z)*a**z*(4-a)**(k-z),4**k)
                       for z in range(j,k+1))
        values=[1-tail(3,j)+tail(1,j) for j in range(k+1)]
        self.assertEqual(min(values),values[idx])
        self.assertGreaterEqual(Fraction(bound.hi,S),min(values))
        self.assertEqual(RES%4,0)


class CalorimetryChecks(unittest.TestCase):
    def test_classical_segment_moments_at_fixed_ends(self):
        for l in (-1,1):
            for n,r,v,a,b in blocks(l,7):
                e,p=direct_segments(l,r,n)
                x=e-e@p
                for k,w in enumerate((v,a,b),2):
                    self.assertAlmostEqual(p@(x**k),val(w),places=12)

    def test_single_pair_of_insertions_has_the_claimed_damping(self):
        # A site flips twice. Its neighbours are fixed and the remaining 15
        # spins have both boundary fields present. Absolute path normalization
        # and the (1-it/beta)^2 prefactor are kept explicitly.
        e,p=direct_segments(-1,-1,15)
        t=val(T0)
        b=val(CENTER)
        w=abs((1-1j*t/b)**2*(p@np.exp(1j*e*t)))
        self.assertLess(w,exp(-t*t*(15*val(A)-val(B)-2/b**2)/2))
        a=2e-5
        y=e-p@e
        exact=(1-1j*a/b)**2*np.exp(2j*a/b)*(p@np.exp(1j*y*a))
        approx=exp(-a*a*(p@(y*y)-2/b**2)/2)
        self.assertLess(abs(exact-approx),3.*18*a**3)

    def test_path_decomposition_on_all_short_rings(self):
        # Repeat the segment accounting with a small artificial maximum length.
        cap=3
        a,b=val(A),val(B)
        for n in range(3,10):
            for mask in range(1<<n):
                hit={k for k in range(n) if (mask>>k)&1}
                if hit:
                    fixed={(k+d)%n for k in hit for d in (-1,0,1)}
                    runs=[]
                    for k in fixed:
                        size=0
                        while (k+size+1)%n not in fixed:
                            size+=1
                        if size:
                            runs.append(size)
                    self.assertLessEqual(len(runs),len(hit))
                    self.assertGreaterEqual(sum(runs),n-3*len(hit))
                    free=sum(r-r//(cap+1) for r in runs)
                    blocks_max=len(runs)+sum(r//(cap+1) for r in runs)
                else:
                    blocks_max=(n+cap)//(cap+1)
                    free=n-blocks_max
                requested=(a-(a+b)/(cap+1))*n-(a+b)-(3*a+b)*len(hit)
                self.assertGreaterEqual(free*a-blocks_max*b,requested-1e-14)

    def test_gaussian_and_exponentially_tilted_tail(self):
        for x in ("0",".5","1.754","1.949","2.35","2.99"):
            p=normal(pt(x))
            self.assertLessEqual(p.lo/S,erf(float(x)/sqrt(2))+2e-15)
            self.assertGreaterEqual(p.hi/S,erf(float(x)/sqrt(2))-2e-15)
        for z in ("1.2","1.8","2.2","2.5"):
            a=float(z)
            mode,mx=weighted_gaussian(pt(z))
            self.assertGreater(val(mode),0)
            for m in np.linspace(-2,4,301):
                f=exp(a*a/2-a*m)*(1+erf((m-a)/sqrt(2)))/2
                self.assertLessEqual(f,val(mx)+2e-11)

    def test_cubic_envelopes_with_gauss_legendre(self):
        row=verified(OUT/"cubic.json")["sides"][1]["tasks"][0][1]
        a={k:box(row["well"][k]) for k in ("x","w","z","k","p","q")}
        n=19000000000
        b=1/box(row["T"])
        nl,nu,sl,su=map(val,gaussians(a,n,b))
        x,w,z,k,p,q=(val(a[y]) for y in ("x","w","z","k","p","q"))
        t=n*val(b)
        u,h=np.polynomial.legendre.leggauss(128)
        y=w*u
        for choose in (-1,1):
            coeff=1+choose*.15*np.sign(y)
            ordered=sqrt(t/pi)*w*(h@(np.exp(-t*k*y*y*(1+coeff*y/x))/np.sqrt(x+y)))
            s=sqrt(z)*u
            d=q*s*s if choose>0 else p*s*s*(1-3*s*s/x)
            normal_mass=sqrt(t/pi)*sqrt(z)*(h@np.exp(-t*d))
            self.assertLessEqual(sl,ordered)
            self.assertLessEqual(ordered,su)
            self.assertLessEqual(nl-1e-8,normal_mass)
            self.assertLessEqual(normal_mass,nu+1e-8)

    def test_all_certificates_and_file_digests(self):
        q=run()
        self.assertEqual(q["decoder"],[38750001,44600000])
        self.assertEqual(q["paired"],[5480000000001,6400000000000])


if __name__=="__main__":
    unittest.main()
