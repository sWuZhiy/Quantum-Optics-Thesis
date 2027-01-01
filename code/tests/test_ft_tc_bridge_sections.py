"""Local FT-TC bridge fixtures, independent of archived results."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from ft_tc_bridge_sections import RADIUS, check_seams, enclose, scaled, section


class BridgeSections(unittest.TestCase):
    def test_fixed_temperature_exit(self):
        row = section("delta", ".14")
        a, b = map(scaled, row["delta"])
        self.assertEqual(b-a, 2*RADIUS)
        self.assertLess(scaled(".40004253"), a)
        self.assertLess(b, scaled(".40004254"))
        self.assertLess(scaled(row["signs"][0][1]), 0)
        self.assertGreater(scaled(row["signs"][1][0]), 0)
        self.assertLess(scaled(row["curve_slope"][1]), 0)

    def test_coincident_energies_and_sextic(self):
        row = section("T", ".4")
        self.assertGreater(scaled(row["T"][0]), scaled(".14112229"))
        self.assertLess(scaled(row["T"][1]), scaled(".14112230"))
        self.assertGreater(scaled(row["a6"][0]), scaled(".00898543"))
        self.assertLess(scaled(row["a6"][1]), scaled(".00898544"))
        self.assertLess(scaled(row["a2"][1]), 0)
        self.assertGreater(scaled(row["F_T"][0]), 0)
        self.assertGreater(scaled(row["F_delta"][0]), 0)

    def test_prevent_joining_lower_root(self):
        rows = [enclose("T", d) for d in (".39", ".4001")]
        cuts = [enclose("delta", t) for t in (".137", ".14")]
        upper = dict(rows=[dict(delta=".39", T=[".18707", ".18708"],
                                g=[".5447", ".5448"], a6=[".0101", ".0102"])])
        high = dict(orientation=1, bracket=[".13823", ".13824"],
                    local=dict(g_local=[".5476", ".5477"], a6=[".00895", ".00896"]))
        low = dict(orientation=-1, bracket=[".10254", ".10256"])
        pocket = dict(pocket=[dict(delta=".4001", roots=[low, high])])
        self.assertEqual(check_seams(rows, cuts, upper, pocket)[".4001"]["T"], high["bracket"])
        pocket["pocket"][0]["roots"].reverse()
        with self.assertRaisesRegex(ArithmeticError, "branches exchanged"):
            check_seams(rows, cuts, upper, pocket)


if __name__ == "__main__":
    unittest.main()
