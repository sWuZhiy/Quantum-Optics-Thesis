"""Exact cold-end constants and exclusion/acceptance of two nearby readout windows."""
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code"/"src"))

from ft_tc_crossing_strip_activation import constants, excitation, ring, isolate
from ft_tc_crossing_strip_window import (BAND, T, P0, Q0, RP, RQ, mid, peaks,
                                        point, box, verified, Family)
from ft_tc_enclosure import S

RUN = ROOT/"results"/"runs"/"2027-01-02-ft-tc-crossing"/"strip"


class ColdAndWindow(unittest.TestCase):
    def test_ground_and_single_excitation(self):
        doc = verified(RUN/"activation.json")
        self.assertEqual(doc["exact"],constants()["exact"])
        a = {k:F(v) for k,v in doc["exact"].items()}
        self.assertEqual(a["Q"]/a["P"]**2,F(7,9))
        self.assertEqual(a["barrier"]/a["P"]**3,F(35,243))
        self.assertEqual(a["edge_leading"]/F("1.2"),F(24,5))
        self.assertEqual(a["a6"],F(4375,497664))
        # One extra ring outside the production run.
        self.assertEqual(ring(7),ring(6))
        self.assertEqual(excitation(7,7*ring(7)[0]),(F(5,12),F(25,96)))
        self.assertEqual(doc["contour"],isolate(
            point("33.5"),point("34.5"),point(".24"),point(".398")))

    def test_window_margins_and_coupling(self):
        doc = verified(RUN/"window.json")
        self.assertEqual(doc["delta"],BAND.pair())
        self.assertEqual(doc["T"],T.pair())
        self.assertLess(box(doc["old"]["P0"]["T"]).hi,box(doc["old"]["B"]["T"]).lo)
        for end in doc["ends"]:
            y = {k:box(v) for k,v in end["values"].items()}
            self.assertTrue(y["P"].lo>P0.hi and y["Q"].lo>Q0.hi)
            self.assertGreater(min(y[k].lo for k in ("A","B")),0)
        g = box(doc["g_common"])
        self.assertTrue(g.lo<point(".547280859").lo<point(".547280868").hi<g.hi)
        self.assertLess(g.hi-g.lo,2*S//10**8)

    def test_untransported_center(self):
        c,w,p,q = peaks(Family(RUN),mid(BAND),0)
        x = c.arc(mid(T))
        self.assertTrue(x["P"].lo>max(P0.hi,(RP*p["P"]).hi))
        self.assertTrue(x["Q"].lo>max(Q0.hi,(RQ*q["Q"]).hi))
        g = box(verified(RUN/"window.json")["g_common"])
        self.assertTrue(g.lo<x["g"].lo<=x["g"].hi<g.hi)


if __name__=="__main__":
    unittest.main()
