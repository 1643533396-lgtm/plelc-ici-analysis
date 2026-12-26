"""Aggregate descriptive statistics, KM estimates and matched comparisons."""

import numpy as np
import pandas as pd
from itertools import combinations
from lifelines import KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test
from lifelines.utils import median_survival_times
from scipy.stats import wilcoxon


def holm(p):
    p = np.asarray(p)
    idx = np.argsort(p)
    ranks = np.maximum.accumulate(p[idx] * np.arange(len(p), 0, -1))
    return np.minimum(1, ranks[np.argsort(idx)])


def summarize(g, out):
    km = []
    follow = []
    desc = []

    def curve(tag, x, tm="time", ev="event"):
        if x.empty:
            return
        m = KaplanMeierFitter().fit(x[tm], x[ev])
        for year in [1, 2, 3]:
            t = year * 365.25
            n = int((x[tm] >= t).sum())
            v = (
                [m.predict(t), *m.confidence_interval_.loc[:t].iloc[-1]]
                if n
                else [np.nan] * 3
            )
            km.append([tag, len(x), int(x[ev].sum()), year, n, *v])

    def describe(tag, x):
        for k in [
            "age",
            "male",
            "ever",
            "adj",
            "induction",
            "induction_chemo",
            "event",
            "death",
            "ebv",
            "fav",
            "progression",
            "concurrent",
            "pneumonitis",
            "esophagitis",
            "hematologic",
            "fatal",
            "interruption",
            "dna0",
            "dna1",
            "dna2",
            "dose",
            "dpf",
        ]:
            if (
                k
                in [
                    "concurrent",
                    "pneumonitis",
                    "esophagitis",
                    "hematologic",
                    "fatal",
                    "interruption",
                    "dose",
                    "dpf",
                ]
                and (x.path == 1).any()
            ):
                continue
            v = x[k].dropna()
            if len(v):
                count = (
                    (v >= 200).sum()
                    if k.startswith("dna")
                    else (v == 1).sum() if k not in ["age", "dose", "dpf"] else None
                )
                desc.append(
                    [
                        tag,
                        k,
                        len(v),
                        count,
                        *v.quantile([0.25, 0.5, 0.75]),
                        v.mean(),
                        v.std(),
                    ]
                )
        for k in ["stage", "path", "technique", "center", "risk"]:
            for level, n in x[k].value_counts().items():
                desc.append([tag, k + "=" + str(level), x[k].count(), n])

    rt = g[g.path != 1]
    for tag, x in [
        ("full", g),
        ("RT", rt),
        ("CRT", g[g.path == 0]),
        ("postRT", g[g.path == 2]),
        ("surgery", g[g.path == 1]),
    ]:
        describe(tag, x)
        curve(tag, x)
    curve("OS", g, "os", "death")
    for tag, q in [("full", g), ("never", g[g.ever == 0]), ("ever", g[g.ever == 1])]:
        m = KaplanMeierFitter().fit(q.os * 12 / 365.25, 1 - q.death)
        follow.append(
            [
                tag,
                len(q),
                q.death.sum(),
                m.median_survival_time_,
                *median_survival_times(m.confidence_interval_).values.flatten(),
            ]
        )
    for key in ["risk", "trajectory", "ebv"]:
        for j, x in g.groupby(key):
            tag = f"{key}={j}"
            curve(tag, x)
            if key == "risk":
                describe(tag, x)
    for j, x in g[g.fav == 1].groupby("ebv"):
        curve(f"favorable EBV={j}", x)
    for day in [60, 90, 180]:
        for tag, x in [("full", g), ("RT", rt)]:
            q = x[x.time > day].copy()
            q["time"] -= day
            for j, v in q.groupby(q.delay <= day):
                curve(f"{tag} D{day} by={int(j)}", v)
    for filename, rows, fields in [
        ("summary", desc, "group field N count Q1 median Q3 mean SD"),
        ("survival", km, "group N events years at_risk survival lower upper"),
        ("followup", follow, "group N deaths median_months lower upper"),
    ]:
        pd.DataFrame(rows, columns=fields.split()).to_csv(
            out / (filename + ".csv"), index=False
        )
    g.groupby(["induction", "risk", "ever"]).event.agg(["size", "sum"]).to_csv(
        out / "figure5_counts.csv"
    )
    tests = []
    for family in ["paired", "trajectory"]:
        batch = []
        for i, j in combinations(range(3), 2):
            if family == "paired":
                x = g[[f"dna{i}", f"dna{j}"]].dropna()
                p = wilcoxon(x.iloc[:, 0], x.iloc[:, 1]).pvalue
            else:
                x = g[g.trajectory.isin([i, j])]
                p = multivariate_logrank_test(x.time, x.trajectory, x.event).p_value
            batch.append([family, i, j, len(x), p])
        tests.extend([r + [q] for r, q in zip(batch, holm([r[-1] for r in batch]))])
    for key in ["trajectory", "risk", "ebv"]:
        x = g[g.trajectory < 3] if key == "trajectory" else g
        tests.append(
            [
                key + " global",
                None,
                None,
                len(x),
                multivariate_logrank_test(x.time, x[key], x.event).p_value,
                None,
            ]
        )
    pd.DataFrame(tests, columns="family first second N P Holm".split()).to_csv(
        out / "comparisons.csv", index=False
    )
