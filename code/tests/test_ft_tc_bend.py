from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_bend import chord, constrain
from ft_tc_isotherm import sample_only_deficit


def data():
    rows = [dict(T=.253, delta=d, order=o) for d,o in
            [(.15,"continuous"), (.16,"first"), (.265,"first"), (.275,"continuous")]]
    line = dict(T="0.253", variable="delta", negative=[".155",".272"],
                roots=[dict(bracket=[".154",".155"], orientation=-1),
                       dict(bracket=[".272",".273"], orientation=1)], width=[".117",".119"])
    return rows, line


class BendTests(unittest.TestCase):
    def test_local_sample_deficit_requires_independent_recheck(self):
        scans = {k: dict(onset=.49, equal=dict(best=dict(kind="sample")))
                 for k in ("coarse","fine","alternative")}
        row = dict(g_local=.5, center=.5, onset_check=None, scans=scans)
        self.assertTrue(sample_only_deficit(row, dict(center="local")))
        self.assertFalse(sample_only_deficit(row, dict(center="onset")))
        scans["fine"]["equal"]["best"]["kind"] = "interior"
        self.assertFalse(sample_only_deficit(row, dict(center="local")))
        scans["fine"]["onset"] = .5
        self.assertFalse(sample_only_deficit(row, dict(center="local")))

    def test_maximum_chord_not_a_fit(self):
        a, b = dict(T=.247, width=[.15,.184]), dict(T=.257, width=[.025,.047])
        middle = constrain(*data())
        self.assertEqual(middle["width"], [.105,.125])
        result = chord(a, middle, b)
        self.assertEqual(result["upper"], .1018)
        self.assertEqual(result["sample_margin"], .0032)
        self.assertTrue(result["excludes_by_core"])
        equality = dict(middle, width=[.1018,.125], core_lower=.1018)
        self.assertFalse(chord(a, equality, b)["excludes_by_core"])

    def test_inconsistent_evidence_is_not_merged(self):
        rows, line = data()
        rows[1]["delta"] = .151
        with self.assertRaises(ValueError):
            constrain(rows, line)
        rows, line = data()
        rows[0]["order"] = "unresolved"
        with self.assertRaises(ValueError):
            constrain(rows, line)
        rows, line = data()
        line["roots"].append(line["roots"][0])
        with self.assertRaises(ValueError):
            constrain(rows, line)
