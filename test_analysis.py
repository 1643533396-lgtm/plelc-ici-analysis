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


if __name__ == "__main__":
    unittest.main()
