import pandas as pd
import numpy as np


def read(path):
    g = pd.read_csv(path)
    req = "age male smoke ecog T N center year induction_chemo induction ever dna0 dna1 dna2 fav1 fav delay time event death dose fractions concurrent pneumonitis esophagitis hematologic fatal interruption stage path os adj gap scan technique progression".split()
    if set(g) != set(req) or g.columns.duplicated().any():
        raise ValueError("Supply only the numeric fields described in DATA.md")
    g = g.apply(pd.to_numeric, errors="raise")
    required = req[:11] + [
        "dna2",
        "fav",
        "time",
        "event",
        "death",
        "stage",
        "path",
        "os",
        "adj",
        "gap",
        "scan",
        "progression",
    ]
    if (
        not np.isfinite(g[required]).all().all()
        or not g.stage.isin(range(4)).all()
        or not g.path.isin(range(3)).all()
    ):
        raise ValueError("Missing required fields or invalid stage/path")
    for (
        c
    ) in "male smoke induction_chemo induction ever fav fav1 event death adj concurrent progression".split():
        if not g[c].dropna().isin([0, 1]).all():
            raise ValueError("Not binary: " + c)
    if not ((g.time > 0) & (g.os >= g.time) & (g.event >= g.death)).all():
        raise ValueError("Check follow-up times and events")
    if (
        not (g.ever == g.delay.notna()).all()
        or ((g.delay < 0) | (g.delay >= g.time)).any()
    ):
        raise ValueError("Check exposure and initiation time")
    if g.loc[g.path != 1, ["dose", "fractions", "concurrent"]].isna().any().any():
        raise ValueError("Missing RT fields")
    if (g.progression > g.event).any() or (
        (g.event == 1) & (g.progression == 0) & (g.death == 0)
    ).any():
        raise ValueError("PFS event must be progression or death")
    if (g[["dna0", "dna1", "dna2", "scan", "gap"]] < 0).any().any() or (
        g.gap > 30
    ).any():
        raise ValueError("Invalid biomarker or assessment timing")
    if (g.loc[g.path != 1, ["dose", "fractions"]] <= 0).any().any():
        raise ValueError("Nonpositive RT denominator or dose")
    g["ebv"] = (g.dna2 >= 200).astype(int)
    g["risk"] = g.ebv + 1 - g.fav
    g["trajectory"] = np.select(
        [g.dna1 < 200, (g.dna1 >= 200) & (g.ebv == 0), g.dna1 >= 200],
        [0, 1, 2],
        default=np.nan,
    )
    g.loc[(g.dna1 < 200) & (g.ebv == 1), "trajectory"] = 3
    g["risk1"] = ((g.dna1 >= 200).astype(int) + 1 - g.fav1).where(g.dna1.notna())
    g["late"] = (g.stage >= 2).astype(int)
    g["surgery"] = (g.path == 1).astype(int)
    g["postrt"] = (g.path == 2).astype(int)
    g["dpf"] = g.dose / g.fractions
    g["era"] = np.select([g.year <= 2018, g.year <= 2021], [0, 1], default=2)
    return g
