import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
import pandas as pd
import numpy as np
from cohort import read
from demo import build
from models import split, encode
from summaries import holm
from treatment import tabulate


class AnalysisTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name) / "data"
        build(self.folder)
        self.path = self.folder / "example.csv"

    def test_delay(self):
        g = read(self.path)
        for os in [False, True]:
            s = split(encode(g), os=os)
            self.assertTrue((s.time > s.start).all())
            np.testing.assert_allclose(
                (s.time - s.start).groupby(s.id).sum(), g.os if os else g.time
            )
            np.testing.assert_array_equal(
                s.groupby("id").event.sum(), g.death if os else g.event
            )
            self.assertTrue((s.loc[s.delay == 0, "ici"] == 1).all())
            self.assertTrue((s.loc[s.delay.isna(), "ici"] == 0).all())
            self.assertTrue((s.loc[(s.delay > 0) & (s.start == 0), "event"] == 0).all())

    def test_threshold(self):
        x = pd.read_csv(self.path)
        x.loc[:2, "dna2"] = [199, 200, 200]
        x.loc[:2, "dna1"] = [np.nan, 199, 200]
        x.loc[:2, "fav"] = [1, 1, 0]
        x.to_csv(self.path, index=False)
        g = read(self.path)
        self.assertEqual(g.risk[:3].tolist(), [0, 1, 2])
        self.assertTrue(np.isnan(g.trajectory[0]))
        self.assertEqual(g.trajectory[1], 3)

    def test_refuse_extra_fields(self):
        g = pd.read_csv(self.path)
        g["unsolicited_column"] = 1
        g.to_csv(self.path, index=False)
        with self.assertRaises(ValueError):
            read(self.path)

    def test_invalid_delay(self):
        g = pd.read_csv(self.path)
        g.loc[0, "ever"] = 1
        g.loc[0, "delay"] = g.loc[0, "time"]
        g.to_csv(self.path, index=False)
        with self.assertRaises(ValueError):
            read(self.path)

    def test_holm(self):
        np.testing.assert_allclose(holm([0.02, 0.001, 0.028]), [0.04, 0.003, 0.04])

    def test_treatment(self):
        out = self.folder / "test"
        tabulate(self.folder / "courses.csv", self.folder / "post.csv", out)
        v = pd.read_csv(out / "treatment.csv")
        r = v[v.field == "status"]
        self.assertEqual(r["count"].sum(), r.denominator.iloc[0])


    def test_landmark_edges(self):
        from landmark import classify
        g = pd.DataFrame({"time": [42, 43, 44, 45], "delay": [0, 42, 43, np.nan]})
        a = classify(g)
        self.assertEqual(a.time.tolist(), [1, 2, 3])
        self.assertEqual(a.started.tolist(), [True, False, False])

    def test_composites_and_days(self):
        a = pd.read_csv(self.folder / "courses.csv").head(4) * 0
        a["days"] = [0, 2, 4, np.nan]
        a["stop"] = [2, 7, 8, 0]
        a.loc[0, ["irae", "colitis", "severe_colitis"]] = [3, 1, 1]
        a.to_csv(self.folder / "courses.csv", index=False)
        out = self.folder / "test"
        tabulate(self.folder / "courses.csv", self.folder / "post.csv", out)
        v = pd.read_csv(out / "treatment.csv").set_index("code")
        self.assertEqual(v.at["ended", "count"], 2)
        self.assertEqual(v.at["ended_or_interrupted", "count"], 3)
        self.assertEqual(v.at["ae_including_interruption", "count"], 2)
        d = pd.read_csv(out / "duration_days.csv", index_col=0)
        self.assertEqual(d.iloc[:, 0].loc[["count", "min", "50%"]].tolist(), [3, 1, 3])

    def test_invalid_organ_grade(self):
        path = self.folder / "courses.csv"
        a = pd.read_csv(path)
        a.loc[0, ["irae", "lung", "severe_lung"]] = [3, 0, 1]
        a.to_csv(path, index=False)
        with self.assertRaises(ValueError):
            tabulate(path, self.folder / "post.csv", self.folder / "test")


if __name__ == "__main__":
    unittest.main()
