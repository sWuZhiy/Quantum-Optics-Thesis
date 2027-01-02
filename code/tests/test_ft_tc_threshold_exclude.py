"""New low-temperature and longitudinal tests, independent of interpolation grids."""
from fractions import Fraction as F
from pathlib import Path
import math
import sys
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_descent_again_probe import load,evaluate,ip,S
from ft_tc_threshold_exclude_powers import BASE,compute,uncertainty,Q,DEN,verified
from ft_tc_threshold_exclude_ten import Node,inputs,poly
from ft_tc_threshold_exclude_grid import D,normal,Node as WideNode,read
from ft_tc_threshold_exclude_bands import BANDS,DC
from ft_tc_threshold_exclude_ground import DS,L,CUT,REF
from ft_tc_threshold_exclude_rect import B0,END,LIMIT
from ft_tc_threshold_exclude_witness import B,A,SMALL,CUT as X_MIN
from ft_tc_threshold_exclude_sharp import HOT,MAX,LOSS
from ft_tc_threshold_exclude_sides import CUTS,Cached,certificate

RUN=BASE.parent.parent/"2027-01-02-ft-tc-threshold"/"exclude"


def record(stem):
    result=verified(RUN/(stem+".json"))
    if not result["passed"]:
        raise ValueError(stem)
    return result


def dense(n,d,x,b,lam):
    """Direct spin basis, periodic closure, no spatial moment polynomials."""
    H=np.zeros((1<<n,1<<n))
    for i in range(1<<n):
        a=[2*((i>>j)&1)-1 for j in range(n)]
        H[i,i]=d*sum(a)/2-.2*sum(a[j-1]*a[j] for j in range(n))
        for j in range(n):
            H[i,i^(1<<j)]=-math.sqrt(x)/2
    e,v=np.linalg.eigh(H)
    q=np.exp(-e*b)/lam**n
    diag=(v*v).T@np.diag(H)
    return q.sum(),-b*q@(e-diag)/(2*x*n)


class Exclusion(unittest.TestCase):
    def test_packed_rounding_against_integer_powers(self):
        old,_=load(BASE)
        for n in range(1,9):
            rows=compute(n,19,7)
            for j,column in enumerate(rows):
                for m,v in enumerate(column,2*j):
                    u=uncertainty(n,m)
                    l,h=old[n-1][j][m-2*j]
                    self.assertLessEqual(l*Q,(v+u)*DEN**m*S)
                    self.assertLessEqual((v-u)*DEN**m*S,h*Q)

    def test_two_new_rings(self):
        data,_=inputs(RUN)
        b,x=BANDS[-1][0],F(".4278")
        p=Node(data,b)
        t=p.moments(x)
        for n in (9,10):
            z,u=dense(n,float(DC),float(x),float(b),p.lam.lo/S)
            v=evaluate(p.weighted[n-1],ip(x))
            self.assertAlmostEqual(t[n].lo/S/z,1.,places=10)
            self.assertAlmostEqual(v.lo/S/u,1.,places=10)
        bound=p.at(x)
        self.assertLess(bound["hi"]-bound["lo"],F("5e-8"))
        q=poly(bound["roots"],9-2*len(bound["roots"]))
        for t in (F("0"),F(".17"),F(".9"),F(1),F(2)):
            v=t**(9-2*len(bound["roots"]))
            for a in bound["roots"]:
                v*=(t*10**7-a)**2
            self.assertEqual(sum(y*t**j for j,y in enumerate(q)),v)

    def test_longitudinal_nodes(self):
        for j,b,x in ((0,B0,F("1.1")),(4,F("7.25"),F(".4")),(8,F("9.3"),F(".416"))):
            tables,_=read(RUN,j)
            p=WideNode(tables,j,b)
            z,_=dense(8,float(D[j]),float(x),float(b),p.lam.lo/S)
            self.assertAlmostEqual(p.moments(x)[8].lo/S/z,1.,places=10)
            beta,d=float(b),float(D[j])
            def normal_root(u):
                v,w=math.exp(-u*d),math.exp(-u*(.8+d)/2)
                return math.log(np.linalg.eigvalsh([[1,w],[w,v]])[-1])
            entropy=normal_root(beta)/beta-(normal_root(beta+1e-4)-normal_root(beta-1e-4))/2e-4
            self.assertAlmostEqual(p.heat.lo/S,entropy,places=9)

    def test_ground_support(self):
        data=record("ground")
        self.assertEqual(list(map(F,data["delta"])),list(DS))
        grid=list(map(F,data["edges"]))
        self.assertEqual((grid[0],grid[-1]),(CUT,L))
        self.assertGreater(F(data["P0"]),REF)
        for row in data["rows"]:
            self.assertGreater(min(map(F,row["margins"])),0)
            self.assertGreater(F(row["lower"])-F(row["upper"]),F(row["m"])*F(data["trial"])**2)
            self.assertGreaterEqual(F(row["m"])*CUT**2,F(data["P0"]))
        wide=record("floor")
        for line in wide["checks"]:
            self.assertGreater(min(map(F,line["gaps"])),0)
        for panel,lo,hi in zip(wide["panels"],D[::2],D[2::2]):
            p=lo
            for a,b in panel:
                self.assertEqual(F(a[0]),p)
                self.assertGreater(min(F(a[-1]),F(b[-1])),0)
                p=F(b[0])
            self.assertEqual(p,hi)

    def test_cold_partitions(self):
        data=record("bands")
        self.assertEqual(data["P0"],record("ground")["P0"])
        t=F("10.4")
        for panel,(end,eps) in zip(data["bands"],BANDS,strict=True):
            self.assertEqual(list(map(F,panel["delta"])),[DC-2*eps,DC+2*eps])
            for row in panel["rows"]:
                a,b=map(F,row["beta"])
                self.assertEqual(a,t)
                self.assertGreater(b,a)
                self.assertGreater(min(map(F,row["reserves"])),0)
                self.assertGreater(min(F(x) for pair in row["secants"] for x in pair),0)
                self.assertLess(F(row["s"]),F(row["X"]))
                t=b
            self.assertEqual(t,end)
            self.assertEqual(1/t,F(panel["T_min"]))

    def test_optical_comparisons(self):
        ground=record("floor")
        for stem,end,key in (("rect",END,"panels"),("sharp",HOT,"optical")):
            data=record(stem)
            self.assertEqual(list(map(F,data["delta"])),list(D[::2]))
            self.assertGreater(F(data["hot"]),0)
            for j,band in enumerate(data[key]):
                left=B0
                floor=LIMIT**2*min(map(F,ground["slopes"][j:j+2]))
                for row in band:
                    a,b=map(F,row["beta"])
                    self.assertEqual(a,left)
                    self.assertGreater(b,a)
                    self.assertEqual(F(row["cap"])+F(data["loss"]),floor)
                    self.assertGreater(F(row["X"]),F(row["s"]))
                    for w in row["ends"]:
                        self.assertGreater(F(w["margin"]),0)
                        self.assertLess(F(row["X"])*F(w["m"])+F(w["chord"]),F(row["cap"]))
                    left=b
                self.assertEqual(left,end)

    def test_one_sided_extensions(self):
        side=record("sides")
        self.assertEqual(side["P0"],record("ground")["P0"])
        data,_=inputs(RUN)
        for group,(base,eps),cuts in zip(side["bands"],BANDS,CUTS,strict=True):
            for right,(panel,end) in enumerate(zip(group,cuts,strict=True)):
                self.assertEqual(list(map(F,panel["delta"])),
                                 [DC,DC+2*eps] if right else [DC-2*eps,DC])
                t=base
                for item in panel["cells"]:
                    a,b=map(F,item["beta"])
                    self.assertEqual(t,a)
                    self.assertGreater(b,a)
                    self.assertGreater(min(map(F,item["reserves"])),0)
                    self.assertGreater(min(F(v) for pair in item["secants"] for v in pair),0)
                    t=b
                self.assertEqual(t,end)
                self.assertEqual(F(panel["T_min"]),1/end)
                if base==BANDS[-1][0]:
                    u,v,w=[Cached(data,q) for q in (a,b,(a+b)/2)]
                    self.assertEqual(item,certificate(u,v,w,eps,F(side["P0"]),bool(right)))

    def test_heat_comparisons(self):
        cold=record("heat")
        peak=record("witness")
        gap=record("sharp")
        self.assertEqual(F(gap["gap"]),1/HOT-1/END)
        self.assertEqual(F(gap["loss"]),LOSS)
        self.assertGreater(F(peak["Q_min"]),MAX)
        self.assertEqual((F(peak["T"]),F(peak["previous"])),(1/B,1/A))
        for item in peak["rows"]:
            self.assertGreater(F(item["Q"]),MAX)
            self.assertGreater(F(item["near"]["margin"]),0)
            for p in item["interior"]:
                self.assertGreater(F(p["margin"]),0)
                self.assertEqual(F(p["m"])+F(p["chord"])/SMALL,F(p["support"]))
                self.assertGreater(F(p["chord"]),0)
            for p in item["before"]:
                self.assertGreater(F(p["margin"]),0)
        self.assertEqual(F(peak["cut"]),X_MIN)
        self.assertLess(F(cold["zero"]["Q"]),F(cold["upper"]))
        self.assertLess(F(cold["upper"]),MAX)
        for j in range(4):
            t=F(cold["zero"]["cold"])
            for row in cold["bands"][j]+gap["heat"][j]:
                a,b=map(F,row["T"])
                self.assertEqual(t,a)
                self.assertGreater(b,a)
                for check in row["checks"]:
                    self.assertGreater(F(check["margin"]),0)
                t=b
            self.assertEqual(t,1/HOT)

    def test_common_temperature_readout(self):
        r=record("reading")
        ground=record("floor")
        g0,g1=map(F,r["g"])
        m,u=map(F,r["M"])
        a,b=map(F,r["x"])
        self.assertEqual(F(r["T"]),F(10,59))
        self.assertLess(16*g0*g0*u,1)
        self.assertGreater(16*g1*g1*m,1)
        self.assertEqual(list(map(F,r["P"])),[a*m,b*u])
        self.assertGreater(a*m,F(".08737"))
        self.assertLess(b*u,F(".09180"))
        self.assertGreater(F(r["loss"]),F(".02178"))
        self.assertGreater(F(r["Q"][0]),F(".003517"))
        self.assertLess(F(r["Q"][1]),F(".004637"))
        self.assertLess(1/A,1/B)
        self.assertGreater(F(r["warmer"]),1/B)
        for j,row in enumerate(r["rows"]):
            self.assertEqual(list(map(F,row["delta"])),[D[2*j],D[2*j+2]])
            self.assertLess(F(row["Q"][0]),F(row["Q"][1]))
            cell=LIMIT**2*min(map(F,ground["slopes"][j:j+2]))
            self.assertEqual(F(row["loss"]),cell-b*F(row["M"][1]))
            self.assertGreater(F(row["loss"])/cell,F(".192"))
            self.assertGreater(LOSS/cell,F(".0395"))
            for tests in row["checks"]:
                for key in ("low","high","warmer","upper"):
                    self.assertGreater(F(tests[key]["margin"]),0)


if __name__=="__main__":
    unittest.main()
