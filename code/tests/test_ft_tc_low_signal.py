"""Thermodynamic readout budgets at the finite-cavity nominal settings."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))

import ft_tc_low_signal as signal
from ft_tc_low_signal import point, box, ZERO, I


class ToyChart:
    # R(t,x)=M(t)-(x-X(t))^2/2, X=.01+.2*t+.3*t^2.
    # At t=0, M=.25 and M', M'', M''' = .1, .3, .9.
    a = [None,[point("-.01")]]

    def at(self,t):
        return self

    def arc(self,t):
        return dict(x=point(".01"),g=point(".5"),Mt=point(".1"),
                    Rxt=point(".2"),Rxx=point("-1"))

    def val(self,x,j,r=0):
        return point({(0,2):".26",(0,3):".54",(1,2):".6",(2,1):"0",(3,0):"0"}[j,r])


class SignalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.folder = ROOT/"results/runs/2027-01-01-ft-tc-lower"
        cls.data = signal.verified(cls.folder/"signal.json")

    def test_chain_rule_at_moving_maximum(self):
        d = signal.derivatives(ToyChart(),ZERO)
        for k,v in dict(Mtt=".3",Mttt=".9",gt_span="-.1",gtt="-.24",gttt="-.42").items():
            self.assertEqual(d[k].pair(),point(v).pair())

    def test_replay(self):
        self.assertEqual(signal.run(self.folder)["cases"],self.data["cases"])

    def test_sorted_intervals_and_readback_limits(self):
        for row in self.data["cases"]:
            for rec in (row,row["wider"]):
                p,q = [{k:box(v) for k,v in rec[st].items()} for st in ("P_station","Q_station")]
                self.assertGreater(p["measured_P"].lo,q["measured_P"].hi)
                self.assertGreater(q["indirect_Q"].lo,p["indirect_Q"].hi)
                for parameter,key in (("eg","G_read"),("et","T_read")):
                    a,b = map(point,rec["limits"][key])
                    def margin(x):
                        z = [signal.readout(s,**{parameter:x}) for s in (p,q)]
                        return signal.gaps(*z)["Q_margin"].lo
                    self.assertGreater(margin(a),0)
                    self.assertLessEqual(margin(b),0)
                with self.assertRaises(ArithmeticError):
                    signal.readout(p,et=I(signal.T_MAX.hi+1))

    def test_relaxed_protocol(self):
        wide,narrow = self.data["cases"]
        def lower(row):
            return box(row["equal_g_budget_margins"]["Q_margin"]).lo
        self.assertLess(lower(wide),0)
        self.assertGreater(lower(wide["wider"]),point("5.99e-9").hi)
        self.assertLess(lower(narrow["wider"]),0)


if __name__=="__main__":
    unittest.main()
