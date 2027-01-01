"""Independent coordinate swaps must preserve both Gibbs references."""
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/src"))
from ft_tc_low_axis import split, summarize
from ft_tc_low_photon import sample

FOLDER = ROOT/"results/runs/2027-01-01-ft-tc-lower"


class AxisTests(unittest.TestCase):
    def test_mixed_scalar(self):
        v = split(dict(PP=0.,PQ=4.,QP=-1.,QQ=5.))
        self.assertEqual(v["T_contribution"],5.)
        self.assertEqual(v["g_contribution"],0.)
        self.assertEqual(v["mixed"],2.)

    def test_full_records(self):
        photon = json.loads((FOLDER/"photon.json").read_bytes())
        old = json.loads((FOLDER/"axis.json").read_bytes())
        for z in old["rows"]:
            states = {r["peak"]*2:r for r in photon["rows"]
                      if r["N"]==z["N"] and r["delta"]==z["delta"] and r["peak"] in ("P","Q")}
            states.update(z["mixed_states"])
            replay = summarize(states)
            self.assertEqual(replay["photon_density"],z["photon_density"])
            self.assertGreater(z["P_infinite"]["P"],z["P_infinite"]["Q"])
            self.assertLess(z["photon_density"]["PP"],z["photon_density"]["QQ"])
            self.assertLess(z["decomposition"]["g_contribution"],0)
            self.assertGreater(z["decomposition"]["T_contribution"],0)
            self.assertGreater(replay["trace_distance"]["min_T_over_max_g"],1)
            for key,val in z["trace_distance"].items():
                self.assertAlmostEqual(replay["trace_distance"][key],val,places=8)
            if z["N"]==4:
                a,b = states["PP"],states["QQ"]
                for name,g,t in (("PQ",a["g"],b["T"]),("QP",b["g"],a["T"])):
                    new,_ = sample(4,z["delta"],name,g,t,None,(24,30))
                    self.assertAlmostEqual(new["mean_n"]/4,z["photon_density"][name],places=12)
                states["PQ"] = states["QP"]
                with self.assertRaises(ArithmeticError):
                    summarize(states)


if __name__=="__main__":
    unittest.main()
