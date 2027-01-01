"""Independent powers and off-grid checks of the expanded cold chart."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))
import ft_tc_deep_trace as trace
from ft_tc_deep_chart import certificates
from ft_tc_deep_series import Long, rem, load_table, spectrum
from ft_tc_enclosure import ZERO
from ft_tc_scale_field import point, box
from ft_tc_scale_series import width, inside
from ft_tc_sextic_box import sextic_box
from ft_tc_upper_join import verified

RUN = ROOT/"results/runs/2027-01-01-ft-tc-deep"


class RingMoments(unittest.TestCase):
    def test_direct_integer_powers(self):
        # Evaluate at h=3. Powers <=2K+1 have no missing closed paths.
        n,k,z = 5,4,8001
        rows,diag = trace.graph(n,k,z)
        v = [0]*(len(rows)+1)
        for i,_ in diag:
            v[i] = 1
        m = 1<<n
        a = np.zeros((m,m),dtype=object)
        for i in range(m):
            spins = [2*((i>>j)&1)-1 for j in range(n)]
            a[i,i] = 8000*sum(s*spins[j-1] for j,s in enumerate(spins))-z*sum(spins)
            for j in range(n):
                a[i,i^(1<<j)] = 60000
        b = np.eye(m,dtype=object)
        for _ in range(2*k+2):
            num = sum(v[i+j]*w*9**j for i,w in diag for j in range(k+1))
            self.assertEqual(num,np.trace(b))
            v = trace.advance(v,rows)
            b = a@b

    def test_worker_reconstruction(self):
        t = point(".125")
        z = {n:load_table(RUN/f"worker/40005-{n}/trace.json","0.40005",n,10)
             for n in (11,12)}
        v = spectrum(t.inv(),point(".40005"),z,10)
        vals = Long(verified(RUN/"series10.json")["rows"][0]).at(t).a
        self.assertTrue(all(not (x-y[0]).sign() for x,y in zip(v,vals,strict=True)))
        with self.assertRaises(ArithmeticError):
            load_table(RUN/"worker/40005-11/trace.json","0.4001",11,9)


class ExtendedArc(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base = verified(RUN/"peaks.json")
        cls.long = verified(RUN/"series9.json")
        cls.final = verified(RUN/"series10.json")
        cls.c = Long(cls.final["rows"][0])

    def test_cold_domain(self):
        ell,disks,_ = certificates()
        self.assertEqual(len(disks),31)
        self.assertGreater(float(ell["gap"]),0)
        self.assertEqual(rem(10,ZERO,3).hi,0)
        for j in range(4):
            self.assertLess(rem(10,self.c.cut,j).hi,rem(9,self.c.cut,j).lo//30)
        with self.assertRaises(ArithmeticError):
            self.c.at(point(".0899"))

    def test_independent_response(self):
        for temp in (".090003",".0942",".12357",".13997"):
            t = point(temp)
            s = self.c.at(t)
            q = sextic_box(t,self.c.d)
            for j,k in enumerate(("a2","a4","a6")):
                self.assertFalse((q[k]-s.a[j][0]).sign())

    def test_nesting(self):
        u,v,w = [z["cases"][0] for z in (self.base,self.long,self.final)]
        for old,new in ((u,v),(v,w)):
            a,b = [box(z["metrics"]["dg"]) for z in (old,new)]
            self.assertTrue(inside(b,a))
            self.assertGreater(width(a),90*width(b))
        self.assertLess(box(w["P"]["T"]).hi,box(w["Q"]["T"]).lo)
        self.assertGreater(box(w["P"]["g"]).lo,box(w["Q"]["g"]).hi)
        self.assertEqual(len(w["cells"]),64)

    def test_new_data_source_checksums(self):
        import hashlib
        for path in RUN.rglob("*.json"):
            for name,h in json.loads(path.read_bytes()).get("hashes",{}).items():
                f = ROOT/name
                self.assertEqual(hashlib.sha256(f.read_bytes()).hexdigest(),h,(path,name))


if __name__=="__main__":
    unittest.main()
