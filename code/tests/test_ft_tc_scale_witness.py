"""Periodic fixed-field checks including the cold-side shift."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
import ft_tc_bridge_rings as base
import ft_tc_scale_witness as audit
from ft_tc_bridge_thermal import point


class WitnessTests(unittest.TestCase):
    def test_tighter_shift(self):
        t,d,h=map(point,(".11989",".40024",".0003"))
        self.assertEqual((audit.periodic(2,t,d,h)-base.trace(t.inv(),d,h,h)).sign(),0)
        for n in (3,4):
            self.assertEqual((audit.periodic(n,t,d,h)-base.periodic(n,t,d,h)).sign(),0)
        with self.assertRaisesRegex(ArithmeticError,"positive series"):
            audit.periodic(7,point(".03"),d,h)

    def test_zero_field_periodic_spectrum(self):
        t,d=map(point,(".12",".40024"))
        b=t.inv()
        u,v=((-b*(point("-.2")+k*d/2)).exp() for k in (-1,1))
        w=(-b*point(".2")).exp()
        sep=((u-v)*(u-v)+4*w*w).sqrt()
        expected=sum(base.power((u+v+k*sep)/2,4) for k in (-1,1))
        self.assertEqual((audit.periodic(4,t,d,point("0"))-expected).sign(),0)

    def test_offsets_are_symmetric(self):
        row=dict(Tc=[".12",".1201"],Ts=[".1202",".1203"],gap=[".0001",".0003"],
                 g=[".54773"]*2,x=[".00001",".00002"],end=1,tag="prior")
        with patch.object(audit,"field_point",side_effect=[
            ArithmeticError("unresolved trace comparison"),dict(witness="NP"),dict(witness="SR")
        ]) as mock:
            data=audit.check_pair(row,point(".40024"))
            self.assertEqual(data["x"],"0.000015")
            ends=[call.args[0] for call in mock.call_args_list[-2:]]
            self.assertEqual((ends[0]+ends[1]).pair(),point(".2401").pair())
            self.assertLess(ends[1].hi,point(".1202").lo)
            self.assertGreater(ends[1].hi,point(".1201").hi)
        with self.assertRaisesRegex(ArithmeticError,"gap mismatch"):
            audit.setup({**row,"gap":["0",".0003"]})
        with self.assertRaisesRegex(ArithmeticError,"opposite sign"):
            with patch.object(audit,"field_point",return_value=dict(witness="NP")):
                audit.check_pair(row,point(".40024"))


if __name__=="__main__":
    unittest.main()
