"""Cox models for PFS/OS and exploratory contrasts. Times are days from t2."""

import warnings
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, CoxTimeVaryingFitter
from lifelines.exceptions import ConvergenceError, ConvergenceWarning
from lifelines.statistics import proportional_hazard_test
from scipy.stats import chi2
from scipy.special import expit
from scipy.optimize import minimize


def encode(g):
    g = g.reset_index(drop=True).copy()
    for k in ["stage", "center", "path", "T", "N", "era"]:
        for val in sorted(g[k].unique())[1:]:
            g[k + "_" + str(val)] = (g[k] == val).astype(int)
    for name, value in [("mid", 1), ("high", 2)]:
        g[name] = (g.risk == value).astype(int)
    return g


def columns(g, key):
    return [c for c in g if c.startswith(key + "_")]


def split(g, td=True, os=False):
    x = g.copy()
    x["id"] = np.arange(len(x))
    if os:
        x["time"] = x.os
        x["event"] = x.death
    x["start"] = 0.0
    if td:
        x["ici"] = (x.delay == 0).astype(int)
        change = (x.delay > 0) & (x.delay < x.time)
        y = x.loc[change].copy()
        y["start"] = y.delay
        y["ici"] = 1
        x.loc[change, "time"] = x.loc[change, "delay"]
        x.loc[change, "event"] = 0
        x = pd.concat([x, y], ignore_index=True)
    else:
        x["ici"] = x.ever
    x["ID"] = x.ici * x.induction
    for r in ["mid", "high"]:
        x[r + "I"] = x[r] * x.ici
        x[r + "D"] = x[r] * x.induction
        x[r + "ID"] = x[r] * x.ID
    return x


class Analysis:
    def __init__(self, g):
        self.g = encode(g)
        self.results = []
        self.tests = []
        self.diagnostics = []
        self.balance = []

    def fit(
        self, name, g, terms, td=False, os=False, weight=None, strata=None, ph=False
    ):
        x = split(g, td, os)
        cols = [k for k in terms if x[k].nunique() > 1]
        if terms[0] not in cols:
            self.diagnostics.append([name, "constant exposure"])
            return
        frame = x[cols + ["time", "event"]].copy()
        if weight is not None:
            frame["weight"] = np.asarray(weight)
        if strata:
            frame[strata] = x[strata]
        try:
            with warnings.catch_warnings(record=True) as alerts:
                warnings.simplefilter("always", ConvergenceWarning)
                if td:
                    frame[["start", "id"]] = x[["start", "id"]]
                    m = CoxTimeVaryingFitter().fit(
                        frame, "event", id_col="id", start_col="start", stop_col="time"
                    )
                else:
                    m = CoxPHFitter().fit(
                        frame,
                        "time",
                        "event",
                        weights_col="weight" if weight is not None else None,
                        robust=weight is not None,
                        strata=strata,
                    )
                for a in alerts:
                    self.diagnostics.append([name, str(a.message).splitlines()[0]])
            if ph:
                result = proportional_hazard_test(m, frame, time_transform="rank")
                for key, row in result.summary.iterrows():
                    self.tests.append(
                        [name + " PH " + key, row.test_statistic, 1, row.p]
                    )
            if not name.startswith("_"):
                self.record(
                    name,
                    len(g),
                    x.event.sum(),
                    m.params_.iloc[0],
                    m.standard_errors_.iloc[0],
                )
            return m
        except (ConvergenceError, np.linalg.LinAlgError) as err:
            self.diagnostics.append([name, str(err).splitlines()[0]])
            if name == "primary":
                raise

    def record(self, name, n, events, b, se):
        if not np.isfinite([b, se]).all() or se <= 0 or abs(b) + 1.96 * se > 700:
            self.diagnostics.append([name, "Unstable estimate suppressed"])
            return
        self.results.append(
            [
                name,
                n,
                events,
                *np.exp([b, b - 1.96 * se, b + 1.96 * se]),
                chi2.sf((b / se) ** 2, 1),
            ]
        )

    def lr(self, title, small, big, df):
        if small is not None and big is not None:
            lr = 2 * (big.log_likelihood_ - small.log_likelihood_)
            self.tests.append([title, lr, df, chi2.sf(lr, df)])

    def interactions(self, g, adjust):
        for td in [True, False]:
            for label, adj in [("raw", []), ("adjusted", adjust)]:
                tag = ("td" if td else "fixed") + " " + label
                a = ["ici", "mid", "high"] + adj
                b = a + ["midI", "highI"]
                c = b + ["induction", "ID", "midD", "highD"]
                e = c + ["midID", "highID"]
                fits = [
                    self.fit("_" + tag + str(j), g, v, td)
                    for j, v in enumerate([a, b, c, e])
                ]
                self.lr(tag + " two-way", fits[0], fits[1], 2)
                self.lr(tag + " three-way", fits[2], fits[3], 2)
                if not (td and adj and fits[3] is not None):
                    continue
                m = fits[3]
                for i in [0, 1]:
                    for j, key in enumerate(["", "mid", "high"]):
                        terms = (
                            ["ici"]
                            + (["ID"] if i else [])
                            + ([key + "I"] if j else [])
                            + ([key + "ID"] if i * j else [])
                        )
                        u = m.params_.index.isin(terms).astype(float)
                        q = g[(g.induction == i) & (g.risk == j)]
                        self.record(
                            f"ind{i} risk{j}",
                            len(q),
                            q.event.sum(),
                            u @ m.params_,
                            np.sqrt(u @ m.variance_matrix_ @ u),
                        )
        for terms in [["risk"], ["mid", "high"]]:
            cross = []
            for k in [c for c in adjust if c.startswith("path_")]:
                for v in terms:
                    g[k + v] = g[k] * g[v]
                    cross.append(k + v)
            base = terms + adjust
            self.lr(
                "pathway " + terms[0],
                self.fit("_path", g, base),
                self.fit("_path_plus", g, base + cross),
                len(cross),
            )

    def weighted(self, g, label, covs):
        z = g[[v for v in covs if g[v].nunique() > 1]].astype(float)
        X = np.column_stack([np.ones(len(z)), (z - z.mean()) / z.std()])
        y = g.ever.to_numpy()

        def objective(beta):
            eta = X @ beta
            return np.sum(np.logaddexp(0, eta) - y * eta), X.T @ (expit(eta) - y)

        opt = minimize(objective, np.zeros(X.shape[1]), jac=True, method="BFGS")
        if np.max(abs(opt.jac)) > 1e-4:
            raise RuntimeError("Propensity score did not converge")
        p = expit(X @ opt.x)
        if np.any((p <= 0) | (p >= 1)):
            raise ValueError("No overlap")
        ow = np.where(y == 1, 1 - p, p)
        ipw = np.where(y == 1, y.mean() / p, (1 - y.mean()) / (1 - p))
        for method, w in [
            ("unweighted", np.ones(len(y))),
            ("overlap", ow),
            ("IPW", ipw),
            ("winsor", np.clip(ipw, *np.percentile(ipw, [1, 99]))),
        ]:
            ess = lambda a: a.sum() ** 2 / (a @ a)
            for var in z:
                parts = []
                for i in [0, 1]:
                    v = z[var].to_numpy()[y == i]
                    wt = w[y == i]
                    mu = np.average(v, weights=wt)
                    variance = np.average((v - mu) ** 2, weights=wt)
                    if len(np.unique(v)) > 2:
                        variance *= ess(wt) / (ess(wt) - 1)
                    parts.append((mu, variance))
                smd = abs(parts[0][0] - parts[1][0]) / np.sqrt(
                    np.mean([a[1] for a in parts])
                )
                self.balance.append(
                    [label, method, var, smd, ess(w), ess(w[y == 1]), ess(w[y == 0])]
                )
            if method != "unweighted":
                self.fit(label + " " + method, g, ["ici"], weight=w)
        self.fit(label + " overlap adjusted", g, ["ici"] + covs, weight=ow)

    def run(self, out):
        g = self.g
        stage, path, center, era, T, N = [
            columns(g, k) for k in ["stage", "path", "center", "era", "T", "N"]
        ]
        adj = stage + path
        bio = ["ebv", "fav"]
        more = bio + ["induction_chemo", "induction"]
        for name, extra in [
            ("raw", []),
            ("stage", stage),
            ("primary", adj),
            ("biomarkers", adj + bio),
            ("induction", adj + more),
            ("year", adj + ["year"]),
            ("era", adj + era),
            ("year center", adj + ["year"] + center),
            ("expanded", adj + more + ["year"] + center),
        ]:
            self.fit(name, g, ["ici"] + extra, True)
        self.fit("no same day", g[g.delay != 0], ["ici"], True)
        self.fit("since 2019", g[g.year >= 2019], ["ici"] + adj, True)
        for c in g.center.unique():
            self.fit("omit " + str(c), g[g.center != c], ["ici"] + adj, True)
        self.fit("OS raw", g, ["ici"], True, True)
        self.fit("OS adjusted", g, ["ici", "late"] + path, True, True)
        self.fit("OS risk", g, ["risk", "late"], os=True)
        tr = g[g.trajectory < 3]
        self.fit("trajectory raw", tr, ["trajectory"])
        self.fit("trajectory", tr, ["trajectory"] + adj, ph=True)
        self.fit("risk", g, ["risk"] + adj, ph=True)
        self.fit("favorable EBV", g[g.fav == 1], ["ebv"] + adj, ph=True)
        for tag, mask in [
            ("gap14", g.gap <= 14),
            ("scan14", g.scan >= 14),
            ("scan28_90", g.scan.between(28, 90)),
        ]:
            self.fit(tag, g[(g.fav == 1) & mask], ["ebv"] + adj)
        combined = self.fit("EBV imaging", g, bio)
        for key in bio:
            self.fit(key + " adjusted", g, [key] + adj, ph=True)
            self.lr("added to " + key, self.fit(key, g, [key]), combined, 1)
        for key in ["ebv", "trajectory", "risk1", "path"]:
            for category, x in g.groupby(key):
                self.fit(key + "=" + str(category), x, ["ici"] + adj, True)
        rt = g[g.path != 1]
        crt = g[g.path == 0]
        for label, x in [("full", g), ("RT", rt)]:
            for day in [60, 90, 180]:
                y = x[x.time > day].copy()
                y["time"] -= day
                y["by"] = (y.delay <= day).astype(int)
                self.fit(label + " day " + str(day), y, ["by"])
        surgical = g[g.path.isin([1, 2])]
        self.fit("Surgical risk", surgical, ["risk"] + stage)
        self.fit("Surgical EBV", surgical, ["ebv"] + stage)
        self.fit("Surgical favorable", surgical[surgical.fav == 1], ["ebv"] + stage)
        self.fit("CRT EBV", crt, ["ebv"] + stage)
        self.fit("CRT favorable", crt[crt.fav == 1], ["ebv"] + stage)
        self.fit("RT fixed", rt, ["ici"] + adj)
        self.fit("RT primary", rt, ["ici"] + adj, True)
        clinical = ["age", "T", "N", "year"] + center + ["induction"] + path
        ext = clinical + ["concurrent", "dose", "dpf"]
        for tag, x in [("RT", rt), ("CRT", crt)]:
            self.fit(tag + " risk", x, ["risk"] + adj)
            self.fit(tag + " clinical", x, ["risk"] + clinical)
            self.fit(tag + " extended", x, ["risk"] + ext, ph=True)
            self.fit(tag + " ICI extended", x, ["ici"] + ext + bio, True)
        self.fit(
            "RT stratified",
            rt,
            ["risk"] + [k for k in ext if k not in center],
            strata="center",
        )
        covs = ["age", "male", "smoke", "ecog", "year"] + T + N + center + path + more
        self.weighted(g, "full", covs)
        self.weighted(rt, "RT", covs)
        self.interactions(g, adj)
        for file, data, cols in [
            ("models", self.results, "model N events HR lower upper P"),
            ("tests", self.tests, "test statistic df P"),
            ("diagnostics", self.diagnostics, "model warning"),
            (
                "balance",
                self.balance,
                "cohort method variable abs_smd ESS treated untreated",
            ),
        ]:
            pd.DataFrame(data, columns=cols.split()).to_csv(
                out / (file + ".csv"), index=False
            )
