"""Independent boundary cases and study-level checks for the trajectory analysis."""
import tempfile
import unittest
from fractions import Fraction as F
from pathlib import Path
from statistics import median

from core import confirmation as c
from core.analyze import analyze, common, changes, sensitivity
from core.check_entry import entry_counts
from reproduce import ROOT, verify


def synthetic(slowing):
    # Link the synthetic acceleration exactly to the required mph/s conversion.
    return [(F(1400-i), F(30), -F(s)*F(22, 15)) for i, s in enumerate(slowing)]


class MeasurementTests(unittest.TestCase):
    def test_confirmation_uses_six_observations(self):
        track = synthetic([0]*11+[F(1, 2)]*6)
        self.assertEqual(c.detect(track, 16, "P"), 11)
        self.assertIsNone(c.detect(track, 15, "P"))
        self.assertIsNone(c.detect(track, 16, "M8"))
        self.assertIsNone(c.detect(track, 16, "D075"))

    def test_episode_precedence(self):
        track = synthetic([0]*11+[1]*9+[0]*12+[1]*6)
        self.assertEqual(list(c.episodes(track, 37, "P")), [(11, 19), (32, 37)])

    def test_ongoing_slowing_needs_a_new_crossing(self):
        track = synthetic([0]*10 + [1]*7)
        self.assertIsNone(c.detect(track, 16, "P"))

    def test_first_entry_and_interpolation(self):
        track = [(F(x), F(15), F(0)) for x in [1077, 1073, 1076, 1074]]
        self.assertEqual(c.first_entry(track), (1, F(3, 40)))
        self.assertEqual(c.first_entry(track, 1), (1, F(1, 10)))
        self.assertEqual(c.state(track, 1, 1, 1)["order"], "at_line")
        self.assertIsNone(c.state(track, 2, 1)["ttsl_s"])

    def test_measurement_units(self):
        sample = c.state([(F(1118), F(15), F(0))], 0, 1)
        self.assertEqual(sample["speed_fts"], 22)
        self.assertEqual(sample["ttsl_s"], 2)
        self.assertEqual(sample["demand_fts2"], F(11, 2))

    def test_checksum(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "wrong.csv"
            path.write_text("time,speed\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "pinned"):
                c.public_tracks(path)


class StudyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = ROOT / "data/trajectories.csv"
        cls.tracks = c.public_tracks(cls.path)
        cls.by_driver = c.run(cls.tracks)
        cls.rows = list(cls.by_driver.values())

    def test_entry(self):
        counts = list(entry_counts(self.tracks))
        self.assertEqual([(a["cutoff_s"], a["grid_before"], a["linear_before"],
                           a["disagreements"]) for a in counts], [(12,7,7,0), (13,7,7,0)])

    def test_windows_and_rules(self):
        self.assertEqual(sum(r["P"]["window_end"]+1 for r in self.rows), 3229)
        for rule, n, before in [("P",31,29), ("R7",32,30), ("D075",32,30), ("M8",31,28)]:
            events = [r[rule] for r in self.rows if r[rule]["event"]["index"] is not None]
            self.assertEqual(len(events), n)
            self.assertTrue(all(r["event"]["order"] == "before" for r in events))
            matched = [r for r in events if r["confirm"]["order"] == "before"]
            self.assertEqual(len(matched), before)
            for r in matched:
                self.assertLess(changes(r["event"], r["confirm"])["ttsl_loss_s"],
                                changes(r["prior"], r["event"])["ttsl_loss_s"])

    def test_matched_delay(self):
        rows = common(self.rows, "confirm")
        self.assertEqual(len(rows), 28)
        for d in self.rows:
            self.assertEqual(d["P"]["event"]["index"], d["M8"]["event"]["index"])
        distance = [r["P"]["confirm"]["distance_ft"]-r["M8"]["confirm"]["distance_ft"]
                    for r in rows]
        self.assertEqual(median(distance), F("10.9625"))

    def test_timing_shift(self):
        counts = {x["event_shift_samples"]: x["demand_up"]
                  for x in sensitivity(self.tracks, self.by_driver)
                  if x["rule"]=="P" and x["offset_ft"]==0
                  and x["event_shift_samples"]==x["confirm_shift_samples"]}
        self.assertEqual(counts, {-1:28, 0:19, 1:19})

    def test_all_tables(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            analyze(self.path, out)
            self.assertEqual(verify(out, ROOT / "expected"), 780)
            (out / "entry_order.csv").write_text("bad\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "entry_order.csv"):
                verify(out, ROOT / "expected")


if __name__ == "__main__":
    unittest.main()
