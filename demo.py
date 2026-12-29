"""Generate independent software test fixtures, never examples for clinical use."""

import numpy as np
import pandas as pd
from pathlib import Path
import sys


def build(folder):
    folder.mkdir(parents=True, exist_ok=False)
    n = 600
    r = np.random.default_rng(47019)

    def binary(p):
        return r.binomial(1, p, n)

    def dna():
        return binary(0.48) * r.integers(200, 9000, n)

    g = pd.DataFrame(
        {
            "age": r.integers(30, 80, n),
            "male": binary(0.5),
            "smoke": binary(0.3),
            "ecog": binary(0.25),
            "T": r.integers(1, 5, n),
            "N": r.integers(0, 4, n),
            "center": r.integers(1, 5, n),
            "year": r.integers(2013, 2025, n),
            "stage": r.integers(0, 4, n),
            "path": r.integers(0, 3, n),
            "induction_chemo": binary(0.7),
            "induction": binary(0.5),
            "dna0": dna(),
            "dna1": dna(),
            "dna2": dna(),
            "fav1": binary(0.5),
            "fav": binary(0.55),
            "gap": r.integers(0, 31, n),
            "scan": r.integers(1, 110, n),
            "adj": binary(0.35),
        }
    )
    g.loc[binary(0.2) == 1, "dna0"] = np.nan
    g.loc[(g.induction_chemo + g.induction) == 0, ["fav1", "dna1"]] = np.nan
    g["time"] = r.integers(30, 2000, n)
    g["event"] = binary(0.55)
    g["progression"] = g.event * binary(0.9)
    g["death"] = np.where(g.progression == 1, binary(0.5), g.event)
    g["os"] = g.time + g.progression * r.integers(1, 700, n)
    delay = r.integers(0, 145, n)
    delay[::10] = 0
    g["ever"] = binary(0.5) * (delay < g.time)
    g["delay"] = np.where(g.ever, delay, np.nan)
    g["technique"] = r.integers(1, 5, n)
    g["dose"] = r.integers(40, 71, n)
    g["fractions"] = r.integers(15, 36, n)
    for key in [
        "concurrent",
        "pneumonitis",
        "esophagitis",
        "hematologic",
        "fatal",
        "interruption",
    ]:
        g[key] = binary(0.1 if key != "concurrent" else 0.65)
    g.loc[g.path == 1, "technique":] = np.nan
    g.to_csv(folder / "example.csv", index=False)
    n1 = g.ever.sum()
    courses = pd.DataFrame(
        {
            "agent": r.integers(0, 11, n1),
            "stop": r.integers(0, 9, n1),
            "days": r.integers(0, 300, n1),
            "irae": r.integers(0, 4, n1),
        }
    )
    for name in ["dermatitis", "thyroid", "hepatitis", "lung", "colitis"]:
        courses[name] = r.binomial(1, 0.2, n1) * (courses.irae >= 2)
        courses["severe_" + name] = courses[name] * (courses.irae == 3)
    courses.to_csv(folder / "courses.csv", index=False)
    n2 = g.progression.sum()
    post = pd.DataFrame({"status": r.integers(0, 3, n2)})
    for col in ["chemotherapy", "immunotherapy", "radiotherapy", "surgery"]:
        post[col] = r.binomial(1, 0.4, n2) * (post.status == 2)
    post.to_csv(folder / "post.csv", index=False)


if __name__ == "__main__":
    build(Path(sys.argv[1]))
