"""Independent integer, series and certificate checks for the two thermal folds."""
from fractions import Fraction as Fr
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_crossing_roots import HERE,polynomial
from ft_tc_crossing_roots_audit import tiles,channel,branch,continuous,fold,roots,warm,cold
from ft_tc_crossing_roots_fold import BASE,lebesgue,nodes,cheb_budget
from ft_tc_crossing_roots_foldtrace import remap
from ft_tc_crossing_roots_trace import ENDS,graph as opened,advance as move_open
from ft_tc_crossing_roots_ring import graph as ring,advance as move_ring
from ft_tc_crossing_roots_schur import (MID,D,HALF,K,K0,S,I,pt,scaled,cheb,dot,
                                       power_eval,enclose)
from ft_tc_scaleup_field_fold import alpha
from ft_tc_upper_join import verified,box


def literal_power_traces(n,edge,field,depth):
    # Direct multiplication without packing or symmetry, on a tiny test chain.
    dim=1<<n
    diag=[]
    for i in range(dim):
        s=[2*((i>>j)&1)-1 for j in range(n)]
        if edge is None:
            path=s+[s[0]]
            v=-4*sum(s)
        else:
            path=[edge[0],*s,edge[1]]
            v=-2*sum(s)-sum(edge)
        diag.append(v+(40 if edge is None else 20)*sum(a*b for a,b in zip(path,path[1:])))
    flip=field*(100 if edge is None else 50)
    u=[[int(i==j) for i in range(dim)] for j in range(dim)]
    for _ in range(depth+1):
        yield sum(u[i][i] for i in range(dim))
        u=[[diag[i]*r[i]+flip*sum(r[i^(1<<k)] for k in range(n))
            for i in range(dim)] for r in u]


class ThermalRoots(unittest.TestCase):
    def test_open_and_periodic_packing(self):
        for edge in (None,*ENDS):
            n=4
            rows,diag=ring(n,5,4) if edge is None else opened(n,5,edge)
            step=move_ring if edge is None else move_open
            v=[0]*(len(rows)+1)
            for i,_ in diag:
                v[i]=1
            for trace in literal_power_traces(n,edge,3,10):
                answer=sum(cnt*sum(v[i+j]*3**(2*j) for j in range(6)) for i,cnt in diag)
                self.assertEqual(trace,answer)
                v=step(v,rows)

    def test_fine_denominator_recovers_diagonal(self):
        for n in range(1,9):
            for a,b in ENDS:
                for i in range(1<<n):
                    s=[2*((i>>j)&1)-1 for j in range(n)]
                    path=[a,*s,b]
                    bonds=sum(r*t for r,t in zip(path,path[1:]))
                    z=2*sum(s)+a+b
                    for offset in (1,2,4):
                        self.assertEqual(remap(n,20*bonds-z,offset),
                                         800000*bonds-(40000+offset)*z)

    def test_squared_polynomial_tail(self):
        points=(Fr(1,97),Fr(2,61),Fr(5,79),Fr(7,43))
        masses=[sum(z**j for z in points) for j in range(9)]
        terms=[(enclose(v),I(0),I(0)) for v in masses]
        r,pp=polynomial(terms)
        for z in points:
            y=enclose(z)
            sq=power_eval(pp,y)
            rem=y*sq/(1-y)
            difference=enclose(z**7/(1-z))-power_eval(r,y)-rem
            self.assertEqual(difference.sign(),0)
            self.assertGreaterEqual(rem.lo,0)
            self.assertLessEqual(rem.hi,(sq/4).hi)

    def test_chebyshev_nodes_recover_zero_field(self):
        table=nodes(0)
        e=cheb_budget()[0]
        self.assertLess(lebesgue().hi,4*S)
        for t in (".20685",".20813",".2095"):
            b=pt(t).inv()
            w=cheb((b-MID)/HALF)
            v=(-b*D).exp()
            l=(-(D+pt(".8"))*b/2).exp()
            disc=((1-v)*(1-v)+4*l*l).sqrt()
            gap=2*disc/(1+v+disc)
            a=alpha(pt(t),D).v
            self.assertLess((dot(w,table[0])-gap*b*(K0-a)).mag(),e.hi)
            self.assertLess((dot(w,table[2*K])+gap).mag(),e.hi)

    def test_continuous_window_implicit_spectrum(self):
        from ft_tc_crossing_roots_channel import Channel,read,ZERO,D0,KREF
        from ft_tc_enclosure import quartic_box
        job=Channel(read(),ZERO)
        for t in map(pt,(".21765",".2179",".21817")):
            b=t.inv()
            w=b*(KREF-alpha(t,D0).v)
            data=job.jets(job.panel(b),ZERO,w)
            self.assertEqual(data["F"].sign(),0)
            self.assertEqual((data["wx"]-b*quartic_box(t,D0,"beta").v).sign(),0)
            self.assertGreater(data["wx"].lo,0)

    def test_coverage_rejects_gap_and_overlap(self):
        with self.assertRaises(ArithmeticError):
            tiles([(I(0,3),I(0,4)),(I(4,8),I(0,4))],I(0,8),I(0,4))
        with self.assertRaises(ArithmeticError):
            tiles([(I(0,5),I(0,4)),(I(4,7),I(0,4))],I(0,8),I(0,4))

    def test_certified_sections_and_fold_topology(self):
        audit=verified(HERE/"audit.json")
        data=lambda name:verified(HERE/(name+".json"))
        self.assertEqual(cold(data("cold")),audit["low"])
        self.assertEqual(warm(data("warm")),audit["warm"])
        self.assertEqual(roots(data("roots")),audit["widths"])
        self.assertEqual(fold(data("fold")),audit["Hessian"])
        self.assertEqual(continuous(data("continuous")),audit["small"])
        self.assertEqual(branch(data("amplitude"),data("interior")),audit["branch"])
        self.assertEqual(channel(data("channel")),audit["channel"])
        widths=[box(v) for v in audit["widths"]]
        self.assertGreater(widths[0].lo,widths[1].hi)
        a,b=data("fold")["folds"][1],data("continuous")["folds"][1]
        self.assertTrue(scaled(".04000319")<box(a["delta"]).lo<box(a["delta"]).hi<
                        scaled(".0400032"))
        self.assertTrue(scaled(".05000115")<box(b["delta"]).lo<box(b["delta"]).hi<
                        scaled(".05000116"))
        law=data("laws")
        self.assertGreater(box(law["first"]["abs_Q_g"]).lo,0)
        self.assertGreater(box(law["second"]["a4"]).lo,0)


if __name__=="__main__":
    unittest.main()
