"""Patient-level internal validation. No treatment received after t2 as predictor."""

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.utils import concordance_index
from lifelines.exceptions import ConvergenceError


def cindex(g, score):
    return concordance_index(g.time, -np.asarray(score), g.event)


def compare(train, test, full=False, held_out=False):
    results = []
    a = ["age", "male", "stage", "fav"] + [
        x for x in ("surgery", "postrt") if train[x].nunique() > 1
    ]
    for cols in [a, a + ["ebv"]]:
        m = CoxPHFitter().fit(train[cols + ["time", "event"]], "time", "event")
        # Keep identical covariate patterns tied despite matrix multiplication noise.
        score = m.predict_log_partial_hazard(test)
        if held_out:
            score = score.groupby([test[c] for c in cols]).transform("mean")
        results.extend(
            [m.concordance_index_, cindex(test, score)]
        )
        if full:
            yield m
    yield np.array(results)


def metrics(g, model, label, rows):
    censor = KaplanMeierFitter().fit(g.time, 1 - g.event)
    for y in (1, 2, 3):
        t = y * 365.25
        s = model.predict_survival_function(g, times=[t]).iloc[0].to_numpy()
        # G(T-) for events, G(t) for patients observed beyond t
        before = (
            censor.predict(np.nextafter(g.time.to_numpy(dtype=float), -np.inf))
            .fillna(1)
            .to_numpy()
        )
        obs = (g.time <= t) & (g.event == 1)
        score = (
            (s[obs] ** 2 / before[obs]).sum()
            + ((1 - s[g.time > t]) ** 2).sum() / censor.predict(t)
        ) / len(g)
        rows.append([label, "Brier", y, score, None, None])
    for i, idx in enumerate(
        np.split(np.argsort(1 - s), [round(len(s) / 3), round(2 * len(s) / 3)]), 1
    ):
        q = g.iloc[idx]
        km = KaplanMeierFitter().fit(q.time, q.event)
        rows.append([label, "3y calibration", i, s[idx].mean(), km.predict(t), len(q)])


def validate(g, B, seed, out):
    rows = []
    for name, q in [("full", g), ("RT", g[g.path != 1])]:
        q = q.reset_index(drop=True)
        ma, mb, base = compare(q, q, True)
        for label, m in [("A", ma), ("B", mb)]:
            metrics(q, m, name + " " + label, rows)
        rng = np.random.default_rng(seed)
        reps = []
        for _ in range(B):
            b = q.iloc[rng.integers(0, len(q), len(q))].reset_index(drop=True)
            try:
                result = next(compare(b, q))
                reps.append(
                    [*result, *[cindex(b, x) for x in [1 - b.fav, b.ebv, b.risk]]]
                )
            except (ConvergenceError, ZeroDivisionError):
                continue
        if not reps or len(reps) < 0.9 * B:
            raise RuntimeError("Insufficient valid paired bootstrap samples")
        arr = np.array(reps)
        for j, key in [(0, "A"), (2, "B")]:
            opt = np.mean(arr[:, j] - arr[:, j + 1])
            rows.append(
                [
                    name + " " + key,
                    "C apparent / corrected",
                    len(arr),
                    base[j],
                    base[j] - opt,
                    B,
                ]
            )
        cs = [cindex(q, x) for x in [1 - q.fav, q.ebv, q.risk]]
        for key, pt, dist in [
            ("B-A", base[2] - base[0], arr[:, 2] - arr[:, 0]),
            ("risk-imaging", cs[2] - cs[0], arr[:, 6] - arr[:, 4]),
            ("risk-EBV", cs[2] - cs[1], arr[:, 6] - arr[:, 5]),
        ] + [
            (k, cs[j], arr[:, 4 + j]) for j, k in enumerate(["imaging", "EBV", "risk"])
        ]:
            rows.append(
                [
                    name + " " + key,
                    "apparent C or difference",
                    len(arr),
                    pt,
                    *np.quantile(dist, [0.025, 0.975]),
                ]
            )
    for center, v in g.groupby("center"):
        if v.event.sum() < 3:
            rows.append(
                [
                    "center " + str(center),
                    "not reported (<3 events)",
                    len(v),
                    None,
                    None,
                    v.event.sum(),
                ]
            )
            continue
        try:
            r = next(compare(g[g.center != center], v, held_out=True))
            rows.append(
                [
                    "center " + str(center),
                    "held-out A / B",
                    len(v),
                    r[1],
                    r[3],
                    v.event.sum(),
                ]
            )
        except (ConvergenceError, ZeroDivisionError):
            rows.append(
                [
                    "center " + str(center),
                    "not estimable",
                    len(v),
                    None,
                    None,
                    v.event.sum(),
                ]
            )
    pd.DataFrame(
        rows,
        columns=["population", "metric", "index_or_n", "estimate", "second", "third"],
    ).to_csv(out / "prediction.csv", index=False)
