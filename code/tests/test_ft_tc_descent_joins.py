"""Replay continuity of the field/temperature joins, including the sharpened gap."""
import sys
import json
from fractions import Fraction as F
from pathlib import Path
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "src"))
from ft_tc_descent_field import FIELD, box, TEMP, scaled, contiguous


def read(label):
    doc = json.loads((FIELD/(label+".json")).read_bytes())
    if not doc["passed"]:
        raise ValueError("incomplete")
    return doc["rows"]


class TemperatureJoins(unittest.TestCase):
    def test_uniform(self):
        q = read("witness")
        middle = [("slope",scaled(".124"),scaled(".128")),
                  ("early",scaled(".142"),scaled(".16")),
                  ("late",scaled(".19"),TEMP.hi)]
        extra = [("slope",scaled(".123"),scaled(".124")),
                 ("early",scaled(".16"),scaled(".163"))]
        for label,regions in (("distance",middle),("sharp",extra)):
            rows = read(label)
            contiguous(rows,"delta",scaled(".38"),scaled(".39"))
            start = 0
            for piece in rows:
                low,high = piece["delta"]
                self.assertEqual(q[start]["delta"][0],low)
                end = start
                while q[end]["delta"][1]!=high:
                    end += 1
                ref = min(F(z["data"][3]["Q"][0]) for z in q[start:end+1])
                start = end+1
                self.assertGreaterEqual(ref,F(piece["Qmin"]))
                for key,a,b in regions:
                    contiguous(piece[key],"T",a,b)
                    for cell in piece[key]:
                        if key=="slope":
                            self.assertLess(F(cell["Pt"]),0)
                        else:
                            self.assertLess(F(cell["Qabs"]),ref)
            self.assertEqual(start,len(q))


if __name__=="__main__":
    unittest.main()
