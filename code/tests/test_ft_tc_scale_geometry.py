"""Fold constants, ordering of observables and rejected extrapolation."""
import copy
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_scale_field import Field,point,box
from ft_tc_scale_fold import limit,coexist
from ft_tc_scale_peaks import observables
from ft_tc_scale_report import offsets,corrections
from ft_tc_scale_series import mid
from ft_tc_enclosure import scaled


class GeometryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        def read(k):
            path=Path(__file__).resolve().parents[2]/"results/runs/2027-01-01-ft-tc-scaling"
            return json.loads((path/(k+".json")).read_bytes())
        cls.window=read("window")
        cls.peaks=read("peaks")["peaks"]
        cls.series=read("scaling")
        cls.fold=read("fold")
        cls.field=Field(read("field"))

    def test_fold_gradient_and_scaled_profile(self):
        limits=limit(self.window["thresholds"]["touch"])
        self.assertEqual({k:v.pair() for k,v in limits.items()},self.fold["limits"])
        row=self.fold["sections"][-1]
        for p in row["points"]:
            result=coexist(box(p["T"]),point(row["delta"]),point(row["cut"]))
            for k,v in result.items():
                self.assertEqual(v.pair(),p[k])
            self.assertLess((box(p["Q_ratio"])-1).mag(),scaled("1e-5"))

    def test_separate_maxima(self):
        z=offsets(self.window,self.peaks)
        self.assertGreater(box(z["g_phi_minus_g_Q"]).lo,scaled("2e-6"))
        p=dict(reversed(list(self.peaks.items())))
        with self.assertRaises(ArithmeticError):
            offsets(self.window,{"phi":p["Q"],"Q":p["phi"]})
        gap=mid(box(self.peaks["phi"]["T"])+box(self.peaks["Q"]["T"]))/2
        y=observables(self.field,gap)
        self.assertLess(y["d_phi"].hi,0)
        self.assertGreater(y["d_Q"].lo,0)
        self.assertGreater(y["d_ratio"].lo,0)

    def test_correction_is_not_automatic(self):
        self.assertEqual(corrections(self.series)["improved"],59)
        bad=copy.deepcopy(self.series)
        r=next(r for r in bad["rows"] if r["tag"]=="1e-8")
        r["relative_error"]["phi"]["next"]=["1","2"]
        with self.assertRaises(ArithmeticError):
            corrections(bad)


if __name__=="__main__":
    unittest.main()
