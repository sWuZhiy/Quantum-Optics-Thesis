"""Checks of the low-field crossing, reconstructed jets and signed N bands."""
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import eigh
from scipy.special import hyp1f1

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_crossing_scaling_rings import B0,D0,FOLDER,LENGTHS
from ft_tc_crossing_scaling_chart import IND,analytic_disk
from ft_tc_crossing_scaling import CHART,pt,overlap,power,root
from ft_tc_crossing_scaling_region import REGION,verify_region,INNER
from ft_tc_crossing_scaling_sections import SECTIONS,reference,cost
from ft_tc_crossing_scaling_tuned import TUNED,paths
from ft_tc_crossing_scaling_quantum import QUANTUM,spectral,Tight,one
from ft_tc_crossing_scaling_signed import SIGNED
from ft_tc_crossing_scaling_sufficient import FUTURE, check
from ft_tc_enclosure import I,S,scaled
from ft_tc_scaleup_dyn_tangent import contrast
from ft_tc_scaleup_field_fold import alpha
from ft_tc_upper_join import verified,box


class CrossingScaling(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=verify_region()

    def test_finite_traces_against_dense_spins(self):
        # Direct spin diagonalization at nonzero h; includes both
        # thermodynamic derivatives of the two finite traces.
        record=verified(FOLDER/"rings.json")
        b,d,h=float(B0),float(D0),.012
        for n in LENGTHS:
            states=np.arange(1<<n)
            sigma=2*((states[:,None]>>np.arange(n))&1)-1
            diagonal=np.sum(sigma*np.roll(sigma,1,axis=1),axis=1)*(-.2)
            field=sigma.sum(axis=1)/2
            matrix=np.diag(diagonal+d*field)
            for k in range(n):
                matrix[states,states^(1<<k)]=h/2
            e,U=eigh(matrix,check_finite=False)
            w=np.exp(-b*e)
            direct=[w.sum(),-e@w,-b*field@(U**2@w)]
            ring=record["traces"][str(n)]
            values=[sum(h**(2*j)*float(col[IND[p]][0]) for j,col in enumerate(ring))
                    for p in ((0,0),(1,0),(0,1))]
            np.testing.assert_allclose(values,direct,rtol=1.e-11)

    def test_path_bound_and_complex_margin(self):
        for a in (1.7,1.94,3.0):
            for j in range(1,10):
                self.assertLessEqual(hyp1f1(j,2*j,-2*a),1/(2*a))
        self.assertEqual(analytic_disk(),verified(CHART)["disk"])
        self.assertLess(box(spectral()["ratio"]).hi,scaled(".98"))

    def test_recentered_response(self):
        data=self.data
        tight=Tight()
        for s in ("0","1e-9","1e-6"):
            t,d=data.t-pt(s),data.d+pt(s)
            direct=alpha(t,d)
            a=data.station(t,d)
            b=tight.at(t,d)
            for k,w in enumerate([direct.v,direct.d,direct.dd]):
                overlap(overlap(w,a.val(t=k)),b.val(t=k))
            overlap(a.F,b.F)
            overlap(a.C,b.C)
        with self.assertRaises(ArithmeticError):
            data.station(data.t+pt("1e-3"),data.d)
        with self.assertRaises(ArithmeticError):
            a.val(pt(".02"))

    def test_uniform_domain(self):
        data=self.data
        audit=verified(REGION)["audit"]
        self.assertGreater(box(audit["depth_ratio"]).lo,4*S)
        self.assertGreater(box(audit["far"]["det"]).lo,0)
        for side in (-1,1):
            d=data.d+side*INNER
            tc,tm=data.change(d),data.turn(d)
            self.assertEqual((tm-tc).sign(),side)
            b=data.at(tm,d)
            self.assertEqual(b.s.F.sign(),side)
            self.assertEqual(b.mt.sign(),0)
            depth=(data.at(tc,d).g-b.g)/power(INNER,2)
            overlap(depth,box(audit["depth_first" if side<0 else "depth_cont"]))
        with self.assertRaises(ArithmeticError):
            root(I(0,S),lambda x:x+1,lambda x:pt("1"),1)

    def test_both_orders_and_two_roots(self):
        rows=verified(SECTIONS)["pairs"]
        self.assertEqual(len(rows),36)
        orders=set()
        for r in rows:
            orders.add(tuple(r["order"]))
            c=cost(box(r["g"]))
            for key in ("start","end"):
                overlap(box(r[key]["M"]),c)
            self.assertLess(box(r["start"]["T"]).hi,box(r["end"]["T"]).lo)
            if r["z"]=="0.000000000001":
                self.assertLess(max(box(v).mag() for v in r["error"].values()),
                                scaled("4.4e-10"))
        self.assertEqual(orders,{("I","I"),("II","II"),("I","II"),("I","TC"),("TC","II")})
        ref=reference(self.data,0,pt("1"))
        overlap(ref["W"],self.data.ref["width"])
        overlap(ref["P_in"],self.data.ref["P_entry_over_sqrt_dg"])
        overlap(ref["Q_in"],self.data.ref["Q_entry_over_dg"])

    def test_taylor_cancellation_and_rational_witnesses(self):
        rec=verified(TUNED)
        path=paths(self.data)
        for key,sign in (("line",-1),("quadratic",1),("flat",-1),("cubic",1)):
            v=path[key]
            self.assertEqual(v["value"].sign(),sign)
            for prior in v["mt"].a[:v["p"]]:
                self.assertEqual(prior.sign(),0)
            self.assertEqual(v["value"].pair(),rec["cases"][key]["value"])
        for item in rec["rational"]:
            self.assertGreater(box(item["gap"]).lo,0)
            self.assertGreater(box(item["start"]["Q"]).lo,0)
            self.assertLess(box(item["end"]["Q"]).hi,0)
            self.assertEqual((item["start"]["kind"],item["end"]["kind"]),("I","I"))

    def test_integer_bands_with_signed_thermal_difference(self):
        base=verified(QUANTUM)["rows"]
        extra=verified(SIGNED)["cases"]
        for key,rows in [("quadratic",base)]+[(k,v["rows"]) for k,v in extra.items()]:
            sign=1 if key in ("quadratic","cubic") else -1
            ykey="Y" if key=="quadratic" else "Y_oriented"
            for row in rows:
                low,high=row["below"],row["above"]
                self.assertLess(low["N"][-1],high["N"][0])
                for band in (low,high):
                    self.assertLess(box(band[ykey]).hi,scaled("1.05"))
                    self.assertGreater(box(band[ykey]).lo,scaled(".95"))
                    self.assertEqual((box(band["hot"]["Y"])-box(band["cold"]["Y"])).sign(),sign)
                self.assertLess(box(low["U"]).hi,scaled(".95"))
                self.assertGreater(box(high["U"]).lo,scaled(".95"))
                self.assertLess(box(high["U"]).hi,scaled("1.05"))
        # This check concerns the limiting formula. It is independent
        # of the proof over integer N intervals above.
        self.assertLess(contrast(131.387,.042342)[1],.95)
        self.assertGreater(contrast(131.388,.042342)[1],.95)

    def test_replay_implicit_branch(self):
        sample=verified(SIGNED)["cases"]["cubic"]["rows"][-1]
        p={k:box(v) for k,v in sample["parameters"].items()}
        band=sample["above"]
        data=verify_region()
        data.chart=Tight()
        self.assertEqual(one(data,p,p["hot"],band["N"],integrated=True),band["hot"])
        with self.assertRaises(ArithmeticError):
            one(data,p,p["hot"],[1,2],integrated=True)

    def test_extensions_to_all_larger_integers(self):
        matrix=verified(FUTURE)["groups"]
        prior=verified(SIGNED)["cases"]
        prior["quadratic"]=dict(rows=verified(QUANTUM)["rows"],implicit=False)
        self.assertEqual(sum(map(len,matrix.values())),13)
        data=verify_region()
        data.chart=Tight()
        for label,rows in matrix.items():
            base=prior[label]
            for i,info in enumerate(rows):
                row=base["rows"][i]
                self.assertEqual(row["above"]["N"],[info["N0"],info["join"]])
                self.assertLess((box(info["Y_oriented"])-1).mag(),scaled(".05"))
                self.assertLess((box(info["U"])-1).mag(),scaled(".05"))
                if i==0:
                    self.assertEqual(check(data,row,base["implicit"]),info)


    def test_first_integer_cover_for_every_protocol(self):
        from ft_tc_crossing_scaling_necessary import DEST,joins,certify
        bands=verified(DEST)["groups"]
        future=verified(FUTURE)["groups"]
        source=verified(SIGNED)["cases"]
        source["quadratic"]=dict(rows=verified(QUANTUM)["rows"],implicit=False)
        data=verify_region()
        data.chart=Tight()
        self.assertEqual(sum(map(len,bands.values())),13)
        for label,rows in bands.items():
            originals=source[label]
            for i,row in enumerate(rows):
                src=originals["rows"][i]
                s=box(row["sref"])
                a,b=joins(dict(sref=s))
                last=row["prior"][-1]
                self.assertEqual(row["prior"],src["below"]["N"])
                n=row["prior"][0]
                self.assertEqual(row["small"]["N"],[1,a])
                self.assertEqual(row["middle"]["N"],[a,b])
                self.assertEqual(row["large"]["first"]["N"],[b,n//5])
                self.assertEqual(row["large"]["second"]["N"],[(n+4)//5,n])
                self.assertEqual(row["first_possible"],last+1)
                self.assertEqual(row["all_from"],future[label][i]["N0"])
                self.assertLess(row["first_possible"],row["all_from"])
                if s.lo==scaled("1e-12"):
                    self.assertLess(10**7*(row["all_from"]-last-1),77*(last+1))
                for part,bound in (("small",".7410"),("middle",".3739")):
                    self.assertLess(box(row[part]["abs_Y_upper"]).hi,scaled(bound))
                left,right=row["large"]["first"],row["large"]["second"]
                side="cold" if row["orientation"]<0 else "hot"
                self.assertEqual(left["side"],side)
                self.assertLess(box(left["ordered"]["Y"]).hi,scaled(".7788"))
                self.assertLess(box(right["U"]).hi,scaled(".9456"))
                self.assertGreater(box(row["middle"]["far"]["D_floor"]).lo,scaled("5e-15"))
                # Boundary N=N(120) is computed a second way in the original below band.
                overlap(box(right["U"]),box(src["below"]["U"]))
                if i==len(rows)-1:
                    checkrow=certify(data,src,originals["implicit"],future[label][i])
                    self.assertEqual(row,checkrow)

    def test_variance_and_small_ring_bounds(self):
        from ft_tc_crossing_scaling_necessary import center_variance,joins
        with self.assertRaises(ArithmeticError):
            joins(dict(sref=pt("1e-8")))
        # An independent zero-field moment calculation on an open
        # transfer product of length 512, counting both periodic endpoints.
        sample=verified(QUANTUM)["rows"][0]
        beta=box(sample["parameters"]["cold"])
        delta=box(sample["parameters"]["d"])
        b=float(beta.pair()[0])
        d=float(delta.pair()[0])
        signs=np.array([-1,1])
        energy=-.2*np.outer(signs,signs)+d*(signs[:,None]+signs)/4
        step=np.exp(-b*energy)
        mat=np.eye(2)
        first=np.zeros((2,2))
        second=np.zeros((2,2))
        for _ in range(512):
            second=second@step-2*first@(energy*step)+mat@(energy**2*step)
            first=first@step-mat@(energy*step)
            mat=mat@step
            norm=mat.trace()
            second,first,mat=second/norm,first/norm,mat/norm
        expectation=first.trace()
        actual=np.array([expectation,second.trace()-expectation**2])/512
        target=[float(k.pair()[0]) for k in center_variance(beta,delta)]
        np.testing.assert_allclose(actual,target,rtol=1e-10,atol=1e-12)


if __name__=="__main__":
    unittest.main()
