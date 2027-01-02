"""Independent ring checks, exact interval vote budgets and a sign failure."""
from fractions import Fraction as F
import math
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))
from ft_tc_descent_vote import (classify, survival, gaussian, D, S, RUN, read, verified,
                                pt, box, pair, power, evaluate)
from ft_tc_descent_vote_modes import PI, BANDS, matrices, sparse, enhancement


def ring(n,h):
    """Direct computational basis, independent of the Pauli-word generator."""
    bits = np.arange(1<<n)
    masks = 1<<np.arange(n)
    z = 1-2*((bits[:,None]&masks)>0).astype(float)
    diagonal = -.2*(z*np.roll(z,1,axis=1)).sum(axis=1)+.19*z.sum(axis=1)
    v = np.zeros((len(bits),len(bits)))
    v[bits[:,None],bits[:,None]^masks] = .5
    return np.diag(diagonal)+h*v,v


def matrix(poly):
    den,rows = sparse(poly,5)
    return np.array([[r.get(j,0)/den for j in range(32)] for r in rows])


class Moments(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data,_ = read()

    def test_direct_finite_ring(self):
        # Center of selected bands, with periodic wrap of a seven-site chain.
        for t,j in ((".125",4),(".15",17),(".195",31)):
            data,record = self.data[t]
            h = F(data["cap"])*(2*j+1)/(2*BANDS)
            beta = 1/float(t)
            ham,v = ring(7,float(h))
            values,basis = np.linalg.eigh(ham)
            p = np.exp(-beta*(values-values[0]))
            p /= p.sum()
            gaps = values[None,:]-values[:,None]
            weights = (p[:,None]-p[None,:])*gaps*(basis.T@v@basis)**2/7
            m1 = weights.sum()
            m3 = (weights*gaps**2).sum()
            e = p@values/7
            thermal = (basis*p)@basis.T
            # Trace out the upper two bits.
            small = np.einsum("ijik->jk",thermal.reshape(4,32,4,32))
            for expected,poly in zip((e,m1,m3),matrices(h),strict=True):
                self.assertAlmostEqual(expected,np.trace(matrix(poly)@small),places=11)
            bounds = record["bands"][j]
            self.assertLess(e,sum(map(float,bounds["energy"]))/2)
            a,b = float(bounds["m1"]),float(bounds["m3"])
            self.assertGreater(m1,a)
            self.assertLess(m3,b)
            for k in (1,3,15):
                sq = (2*math.pi*k/beta)**2
                response = (weights/(gaps**2+sq)).sum()
                self.assertGreater(response,a*a/(b+a*sq))

    def test_static_traces(self):
        for t in (".125",".195"):
            data,_ = self.data[t]
            ref = data["ref"]
            beta = 1/float(t)
            s = float(ref["M_star"][1])
            transfer = np.array([[math.exp(beta*(.2*a*b-.095*(a+b)))
                                  for a in (-1,1)] for b in (-1,1)])
            log_lam = math.log(np.linalg.eigvalsh(transfer)[-1])
            for k in (311,1523,2097,3715):
                h = float(data["cap"])*(k+.5)/data["n"]
                logs = [math.log(np.exp(-beta*np.linalg.eigvalsh(ring(n,h)[0])).sum())
                        for n in (7,8)]
                common = beta*s*h*h+log_lam
                # Z_8/Z_7 <= Perron <= Z_8^(1/8).
                a,b = [v/data["unit"] for v in data["values"][k]]
                self.assertLess(common-logs[1]/8,b+1e-12)
                self.assertGreater(common-logs[1]+logs[0],a-1e-12)

    def test_positive_mode_truncation(self):
        args = tuple(pt(s) for s in (".125",".543",".45",".91"))
        a,b = enhancement(*args,order=12)
        c,d = enhancement(*args)
        self.assertTrue(c.lo>a.hi>S and d.lo>b.hi>0)


class Votes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = verified(RUN/"vote/votes.json")

    def test_noise(self):
        self.assertEqual(round(PI.lo/S,15),round(math.pi,15))
        for j in (0,16,63,127,256,512,999):
            z = j/D
            norm = math.erfc(z/math.sqrt(2))/2
            q,bridge,m2,m4 = gaussian()[j]
            self.assertAlmostEqual(q.lo/S,norm,places=14)
            # Independent quadrature in u=sin(theta) for the bridge variance.
            x,w = np.polynomial.legendre.leggauss(96)
            a = (x+1)*math.pi/4
            integral = sum(b*math.cos(y)*math.erfc(z/(math.sqrt(2)*math.cos(y)))/2
                           for y,b in zip(a,w))*math.pi/4
            self.assertAlmostEqual(bridge.lo/S,integral,places=9)
            density = math.exp(-z*z/2)/math.sqrt(2*math.pi)
            self.assertAlmostEqual(m2/S,1-2*(norm+z*density),places=13)
            self.assertAlmostEqual(m4/S,3*m2/S-2*z**3*density,places=13)
        self.assertLess(survival(13*S,1).hi,pt("1e-30").lo)
        self.assertEqual(survival(-13*S,1).hi,S)

    def test_label_free_detector(self):
        args = (".045",".066",".10323",".5")
        self.assertEqual(classify(["-.045",".066","-.10323"],*args),0)
        self.assertEqual(classify(["-.05",".10","-.104"],*args),1)
        self.assertEqual(classify(["-.05",".07","-.103"],*args),-1)
        self.assertRaises(ArithmeticError,classify,[],".045",".066",".055","1")

    def test_verified_budgets(self):
        cases = self.result["cases"]
        self.assertTrue(cases["plain-270"]["certified"])
        self.assertTrue(cases["pair-260"]["retains_both"])
        self.assertTrue(cases["tail-70"]["certified"])
        self.assertFalse(cases["tail-70"]["retains_both"])
        self.assertTrue(cases["error-1000"]["certified"])
        self.assertFalse(cases["bare-300"]["certified"])
        for row in cases.values():
            result = pair(row["evidence"],row["rho"])
            self.assertEqual(result,{k:row[k] for k in result})
            if "coarse" in row:
                c = row["coarse"]
                for a,b in zip(c["stats"],row["stats"],strict=True):
                    self.assertLessEqual(F(a["rate"]),F(b["rate"]))
            if row["certified"]:
                self.assertLess(F(row["joint_error"]),F(".01"))
                for x in row["stats"]:
                    n = x["budget"]["count"]
                    decay = 1-pt(x["rate"])
                    self.assertLess(power(decay,n).hi,S//200)
                    self.assertGreaterEqual(power(decay,n-1).hi,S//200)

    def test_false_positive(self):
        d = self.result["negative_control"]
        records,p0 = read()
        ref = records[d["T"]][0]["ref"]
        self.assertLess((box(ref["P"])-p0).hi,0)
        design = self.result["cases"][d["device"]]
        self.assertEqual(d["positive"],evaluate(d["evidence"],1,design["rho"]))
        self.assertTrue(d["positive"]["budget"])
        self.assertLess(F(d["union"]),F(".015"))


class Transfer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.three = verified(RUN/"vote/transfer.json")
        cls.fine = verified(RUN/"vote/detail.json")

    def test_cold_nine_ten_inertia_support(self):
        from ft_tc_descent_size_low import basis
        old = verified(RUN/"size/low.json")["cold"]
        r = self.fine["cold"]
        before,after = box(old["P0"]),box(r["P0"])
        self.assertTrue(before.lo<after.lo<after.hi<before.hi)
        d,h = F(".38"),F(r["h"])
        for n in (9,10):
            sites = basis(n,True)
            adjacency = np.array([np.bincount(s[3],minlength=len(sites)) for s in sites])
            static = np.diag([float(a+d*m) for a,m,_,_ in sites])
            # An orthonormal orbit basis uses the geometric mean of the two counts.
            ham = static-float(h)/2*np.sqrt(adjacency*adjacency.T)
            e = np.linalg.eigvalsh(ham)[0]
            self.assertAlmostEqual(e,float(F(r[f"E{n}"])),places=11)
        self.assertLess(F(r["m_lower"]),(F(r["E9"])-F(r["E10"]))/h**2)

    def test_transfer_vs_direct(self):
        from ft_tc_descent_vote_transfer import count
        tests = self.three["checks"]
        self.assertFalse("shots" in tests[0])
        for row in tests:
            for x in row["states"]:
                chk = evaluate(x["evidence"],x["side"],row["rho"])
                self.assertEqual(chk["rate"],x["rate"])
                self.assertEqual(count(pt(x["rate"])),x["budget"])
            if "shots" in row:
                self.assertLess(F(row["union"]),F(".01"))
        self.assertEqual(tests[2]["shots"],[5632,4017,34])
        self.assertEqual(tests[3]["shots"],[852,132,34])
        self.assertEqual(tests[5]["shots"],[8442,24,16])

    def test_median_refinement(self):
        from ft_tc_descent_vote_transfer import count
        doc = self.fine
        self.assertEqual(doc["order"],[".125",".15",".195"])
        records = doc["trials"]
        for first,fine in zip(records[::2],records[1::2],strict=True):
            self.assertEqual(first["N"],fine["N"])
            self.assertEqual(2*first["split"],fine["split"])
            for k in ("old","refined"):
                self.assertLessEqual(F(first[k]["rate"]),F(fine[k]["rate"]))
            self.assertLessEqual(F(fine["old"]["rate"]),F(fine["refined"]["rate"]))
        for row in doc["common"]:
            for s,item in zip((1,-1,-1),row["states"],strict=True):
                rate = evaluate(item["evidence"],s,"1")["rate"]
                self.assertEqual(rate,item["rate"])
                self.assertEqual(count(pt(rate)),item["budget"])
            if "shots" in row:
                self.assertLess(F(row["union"]),F(".01"))
        self.assertEqual(doc["common"][0]["N"],10**9)
        self.assertIn("shots",doc["common"][0])


class MidpointDiagnostic(unittest.TestCase):
    """Independent floating checks of the integral directions at drift endpoints."""
    def test_masses_and_tails(self):
        device = verified(RUN/"vote/votes.json")
        data,_ = read()
        for tag in ("tail-70","pair-260","pair-400","error-1000"):
            test = device["cases"][tag]
            cases = [(".125",1,test["evidence"][0]),(".195",-1,test["evidence"][1])]
            if tag=="pair-400":
                cases.append((".15",1,device["negative_control"]["evidence"]))
            for t,side,ev in cases:
                for sign in (-1,1):
                    g = float(data[t][0]["ref"]["g_set"])+sign*float(test["g_error"])
                    gamma = 1+sign*.001
                    l,u,c = self.midpoint(data[t],test,side,g,gamma)
                    self.assertGreater(l,float(ev["l"]))
                    self.assertLess(u,float(ev["u"]))
                    self.assertLess(c,float(ev["other"]))

    @staticmethod
    def midpoint(data,test,side,g,gamma):
        from scipy.special import ndtr
        field,modes = data
        ref = field["ref"]
        t = float(ref["T"])
        n = test["N"]
        step = float(field["cap"])/field["n"]
        h = step*(np.arange(field["n"])+.5)
        y = h/(4*g)
        s = float(ref["M_star"][1])
        d = np.mean(np.array(field["values"],float),axis=1)/field["unit"]
        density = step*np.exp(-n*(d+(1/(16*g*g)-s)*(h*h-.03)/t))
        ratio = 2*t*np.sinh(.5/t)
        variance = .5/np.tanh(.5/t)-t
        osc = np.sqrt(variance/(2*n))
        free = np.sqrt(1/(8*t*n))
        gates = list(map(float,test["gates"]))
        a,b,c = (x/gamma for x in gates)
        win,lose = ((c,np.inf),(a,b)) if side>0 else ((a,b),(c,np.inf))

        def phi(z):
            return np.exp(-z*z/2)/np.sqrt(2*np.pi)

        def probability(gate,bridge):
            def tail(z):
                if bridge:
                    z = z/free
                    tailpos = np.sqrt(np.pi/2)*(phi(z)-np.abs(z)*ndtr(-np.abs(z)))
                    return np.where(z>=0,tailpos,1-tailpos)
                return ndtr(-z/osc)
            x,y1 = gate
            p = tail(x-y)+tail(x+y)
            if np.isfinite(y1):
                p -= tail(y1-y)+tail(y1+y)
            return p

        freq = (2*np.pi*np.arange(1,49)*t)**2
        proj = t/((1+freq)*variance)
        band = modes["bands"]
        m1,m3 = np.array([[float(r["m1"]),float(r["m3"])] for r in band]).T
        d = 8*g*g*m1[:,None]**2/(m3[:,None]+freq*m1[:,None])/(1+freq)
        repeat = len(h)//len(band)
        boost = np.repeat(np.exp(d@(1-proj)),repeat)
        drift = np.repeat(d@proj,repeat)
        dist = np.clip(np.minimum(y-win[0],win[1]-y)/osc,0,12)
        m2 = 1-2*(ndtr(-dist)+dist*phi(dist))
        m4 = 3*m2-2*dist**3*phi(dist)
        l = density@(boost*probability(win,False)+drift*m2+drift**2*m4/6)
        u = ratio*(density@probability(lose,True))
        c = ratio*(density@(1-probability(win,True)))
        return l,u,c
